# Large orders for a flat top with a linear angular term in every dimension

Let \(K\) be a field of characteristic zero and \(\Lambda_n\) the factorial
functional on \(K[x_1,\dots,x_n]\). Put \(S=x_1+\dots+x_n\), let \(n\ge2\)
and \(D\ge2\), and
\[
 f=S^D+c\,x_1S^{D-2},\qquad c\in K .
\]
The target is that no two consecutive positive moments \(\Lambda_n(f^m)\),
\(\Lambda_n(f^{m+1})\) vanish. The
[note on moment windows for this family](FLAT_TOP_LINEAR_ANGULAR_TERM_WINDOWS.md)
reduces it to the coprimality of two polynomials \(P_m\), \(P_{m+1}\) in
\(c\), and the
[note on the two-moment window](FLAT_TOP_LINEAR_ANGULAR_TERM_TWO_WINDOW.md)
proves it in two variables. This note treats \(n\) variables at large orders
and a large top degree. It follows a common root \(c\) through the number
\(h=c/D\).

- **Escaping roots.** For every real \(D\ge\max(6400,2n)\) and every order
  \(m\ge100n^2\), the polynomials \(P_m\) and \(P_{m+1}\) have no common
  complex root with \(|c|\ge\max(40n^2,600)\,D\). With the inequality of
  A. A. Markov in its sharp form the radius is \(40n^2D\), which differs
  only for \(n=2,3\). The constants are explicit and not optimized.
- **The disc.** For every real \(D\ge\max(6400,2n)\) and every order
  \(m\ge m_0(n)=2\cdot10^6\,n+100\,n^4\) they have no common root with
  \(|c|\le\max(40n^2,600)\,D\).
- **Together.** For every \(n\ge2\) the target holds for every integer
  \(D\ge\max(6400,2n)\) at every order \(m\ge m_0(n)\).
- **A bounded disc for every top degree.** For every \(R>0\), every real
  \(D\ge2\) and every order \(m\ge m_1(n,R)\) they have no common root with
  \(|c|\le RD\). The order \(m_1(n,R)\) is explicit and grows exponentially
  in \(R\). For \(D<6400\) this is the only statement of the note.
- **Every order.** Every root of \(P_m\) satisfies \(|c|\ge nD\), for every
  real \(D\ge1\).
- **Not proved here.** The orders below \(m_0(n)\), and the top degrees
  below \(\max(6400,2n)\). For a given \(n\) the first is a bounded range of
  orders for infinitely many top degrees, so it is not a finite computation.
  For \(n\ge3\) this note settles no top degree at every order.
- In the disc the complex logarithms of the two determinants are compared to
  the second order in \(1/m\). Three sum rules for the traces identify the
  terms of the first order. A common root would be a zero of an explicit
  polynomial in \(h\) up to an error of the order \(1/m\), and that
  polynomial has only the zeros \(0\) and \(h_D<n\), where \(P_m\) has no
  root.
- The proof for the escaping roots extends the comparison of two consecutive
  orders through the tridiagonal matrix of the two-variable note. Three
  things are new. The completed Laguerre polynomial differs from
  \(c^{\,n-1}P_m\) by a polynomial of degree \(n-2\), which is kept. The
  logarithms of the two determinants are compared without dividing by the
  size of the matrix, so that the logarithm of that polynomial cancels up to
  a term of the order \(m^{-2}\). And the normalized traces of the powers of
  the matrix are polynomials in \(1/m\), so by an inequality of the type of
  A. A. Markov for the derivative of a polynomial they change by a term of
  the order \(m^{-2}\) from one order to the next. Such an inequality is
  proved here with the constant \(8\) in place of the sharp constant \(1\).
- The reduction in a bounded disc, with the value of the first correction at
  a zero of the limit, and the outline for the escaping roots were proposed
  by the repository owner on 25 December 2026. The proofs, the constants and
  the treatment of the disc through the determinants were written here.
- Nothing here was reviewed outside this project, and no novelty is claimed.
  A script tests the identities and the constants. No proof below uses it.

## Notation

Throughout, \(n\ge2\) and \(m\ge1\) are integers and \(D\ge2\) is a real
number. Put
\[
 N_m=m+n-1,\qquad q_m=(D-1)m+n,\qquad \sigma_m=q_m+N_m=Dm+2n-1,
\]
\[
 P_m(c)=\sum_{k=0}^m\binom{N_m}{k}\,(q_m)_k\,c^{m-k},
\]
where \((q)_k=q(q+1)\cdots(q+k-1)\). For an integer \(D\) this is the moment
polynomial of the note on moment windows, where
\(\Lambda_n(f^m)=\frac{m!\,(q_m-1)!}{(m+n-1)!}P_m(c)\). The coefficients of
\(P_m\) are positive, so \(P_m(0)\ne0\). For a complex number \(c\) put
\[
 h=\frac cD,\qquad z=1+\frac c{mD}=1+\frac hm .
\]
The norm of a matrix is the operator norm for the Euclidean norm.

## The completed polynomial and its matrix

Put
\[
 H_m(c)=\sum_{k=0}^{N_m}\binom{N_m}{k}(q_m)_k\,c^{N_m-k},\qquad
 T_m(c)=\sum_{i=0}^{n-2}\binom{N_m}{i}(q_m)_{N_m-i}\,c^{\,i}.
\]
Then \(H_m=c^{\,n-1}P_m+T_m\): the polynomial \(T_m\) consists of the terms
of \(H_m\) of degree below \(n-1\). Since
\((q_m)_{N_m}/(q_m)_{N_m-i}=\prod_{l=1}^{i}(\sigma_m-l)\),
\[
 \tau_m(c)=\frac{T_m(c)}{T_m(0)}
 =\sum_{i=0}^{n-2}\binom{N_m}{i}\frac{c^{\,i}}{\prod_{l=1}^{i}(\sigma_m-l)} .
\]
For \(n=2\) one has \(\tau_m=1\).

**Lemma (The completed polynomial and its tridiagonal matrix in n variables).**

Let \(J_m\) be the complex symmetric tridiagonal matrix with rows and columns
\(0,\dots,N_m-1\), diagonal entries \(2j+1-\sigma_m\), and the entry
\(i\sqrt{j(\sigma_m-j)}\) at \((j-1,j)\) and at \((j,j-1)\) for
\(1\le j\le N_m-1\). Then \(\det(c-J_m)=H_m(c)\). Put \(W_m=mD+J_m\) and
\(A_m=W_m/(mD)\). The diagonal entries of \(W_m\) are \(2(j-n+1)\). For
every complex \(c\),
\[
 (mD)^{N_m}\det(z-A_m)=H_m(c),\qquad
 \det(1-A_m)=\frac{(q_m)_{N_m}}{(mD)^{N_m}}>0,
\]
and a number \(c\ne0\) is a root of \(P_m\) if and only if
\[
 \det(z-A_m)=\tau_m(c)\,\det(1-A_m). \tag{1}
\]
The matrix \(A_m\) is similar to a real matrix, so the traces of its powers
are real.

*Proof.* Write \(\sigma=\sigma_m\) and
\(p_k(c)=\sum_{j=0}^k\binom kj(\sigma-k)_j\,c^{k-j}\) for \(k\ge0\), with
\(p_{-1}=0\). We claim that
\[
 p_{k+1}=(c-(2k+1-\sigma))\,p_k+k(\sigma-k)\,p_{k-1}.
\]
Put \(s=\sigma-k\). The coefficient of \(c^{k+1-j}\) on the left is
\(\binom{k+1}j(s-1)_j=\binom{k+1}j(s-1)(s)_{j-1}\). On the right it is
\[
 \binom kj(s)_j+(s-k-1)\binom k{j-1}(s)_{j-1}+k\,s\binom{k-1}{j-2}(s+1)_{j-2}
 =(s)_{j-1}\Bigl(\binom kj(s+j-1)+(s-k-1)\binom k{j-1}+k\binom{k-1}{j-2}\Bigr).
\]
In the bracket the coefficient of \(s\) is
\(\binom kj+\binom k{j-1}=\binom{k+1}j\). With
\(k\binom{k-1}{j-2}=(j-1)\binom k{j-1}\) and
\((k-j+1)\binom k{j-1}=j\binom kj\) the constant term is
\((j-1)\binom kj-(k+2-j)\binom k{j-1}=-\binom kj-\binom k{j-1}=-\binom{k+1}j\).
This proves the claim. The leading principal minors of \(c-J_m\) satisfy the
same recurrence, because the product of the two entries of \(J_m\) between
\(k-1\) and \(k\) is \(-k(\sigma-k)\). So \(\det(c-J_m)=p_{N_m}(c)\), and
\(p_{N_m}=H_m\) because \(\sigma-N_m=q_m\).

Since \(z-A_m=(c-J_m)/(mD)\), the first formula follows, and the second is
its case \(c=0\) with \(H_m(0)=(q_m)_{N_m}\). Dividing
\(H_m(c)=c^{\,n-1}P_m(c)+T_m(c)\) by \(H_m(0)=T_m(0)\) gives (1) for the
roots of \(P_m\), and conversely (1) gives \(c^{\,n-1}P_m(c)=0\).
Conjugation by the diagonal matrix with the entries \(i^{\,j}\) turns
\(A_m\) into a real matrix. \(\square\)

**Lemma (The norm of the matrix of an order in n variables).**

Let \(m\ge n\) and \(D\ge16\), and put \(\varepsilon=4/\sqrt D\). Then
\(\|A_m\|\le\varepsilon\). So every eigenvalue of \(A_m\) has absolute value
at most \(\varepsilon\), and \(|\operatorname{tr}A_m^k|\le N_m\varepsilon^k\)
for every \(k\ge1\).

*Proof.* The diagonal entries \(2(j-n+1)\) of \(W_m\), for
\(0\le j\le m+n-2\), have absolute value at most \(2m\). The other entries
have absolute value at most \(\sqrt{(m+n-2)(Dm+2n-1)}\le m\sqrt{2(D+2)}\).
The part of \(W_m\) off the diagonal is \(i\) times a real symmetric
tridiagonal matrix with zero diagonal, and the norm of such a matrix is at
most its largest absolute row sum, so at most twice its largest entry. So
\(\|A_m\|\le2/D+2\sqrt{2(D+2)}/D\). For \(D\ge16\) one has
\(2(D+2)\le\frac94D\) and \(2/D\le\frac12D^{-1/2}\), so
\(\|A_m\|\le\frac72D^{-1/2}\). \(\square\)

## The traces at two consecutive orders

Put
\[
 \beta_k(m)=\operatorname{tr}A_m^k,\qquad
 \alpha_k(m)=\frac{\beta_k(m)}{N_m}.
\]

**Lemma (The traces of the powers are polynomials in the order, in n variables).**

Let \(k\ge1\). There is a real polynomial \(\pi_k\) of degree at most \(k\),
depending on \(n\) and \(D\), with
\(\operatorname{tr}W_m^k=N_m\,\pi_k(m)\) for every integer \(m\ge1\). So
there is a real polynomial \(Q_k\) of degree at most \(k\) with
\(\alpha_k(m)=Q_k(1/m)\) for every integer \(m\ge1\).

*Proof.* This is the proof of the lemma on the traces in the two-variable
note, with other weights. Put \(d_j=2(j-n+1)\) and
\(w_j=-j(Dm+2n-1-j)\) for every integer \(j\). Give a step by \(0\) at \(j\)
the weight \(d_j\), a step from \(j-1\) to \(j\) the weight \(w_j\) and a
step from \(j\) to \(j-1\) the weight \(1\). The entry of \(W_m^k\) at
\((j,j)\) is the sum of the weights of the closed walks of length \(k\) from
\(j\) that stay in \(\{0,\dots,N_m-1\}\). Let \(p_k(j,m)\) be the sum of the
weights of all closed walks of length \(k\) from \(j\) on the integers. It
is a polynomial in \(j\) and \(m\) of total degree at most \(k\). For
\(0\le i<k/2\) let \(g_{k,i}(m)\) be the sum of the weights of the closed
walks of length \(k\) from \(N_m-1-i\) that pass the edge
\(\{N_m-1,N_m\}\). It is a polynomial in \(m\) of degree at most \(k\), and
each of its terms has the factor \(w_{N_m}=-N_m\,q_m\). A closed walk of
length \(k\) from \(N_m-1-i\) with \(i\ge k/2\) does not reach \(N_m\).

Since \(w_0=0\), a closed walk that passes the edge \(\{-1,0\}\) has weight
\(0\). A closed walk from \(j\) with \(0\le j\le N_m-1\) that leaves
\(\{0,\dots,N_m-1\}\) passes \(\{-1,0\}\) or \(\{N_m-1,N_m\}\), and a walk
from a negative integer that passes \(\{N_m-1,N_m\}\) also passes
\(\{-1,0\}\). Hence
\[
 \operatorname{tr}W_m^k=\sum_{j=0}^{N_m-1}p_k(j,m)-\sum_{0\le i<k/2}g_{k,i}(m).
\]
For an integer \(\nu\ge0\) the sum \(\sum_{j=0}^{N-1}j^\nu\) is a polynomial
in \(N\) of degree \(\nu+1\) that vanishes at \(N=0\). With \(N=m+n-1\) the
first sum is a polynomial in \(m\) of degree at most \(k+1\) that is
divisible by \(m+n-1\), and so is the second, of degree at most \(k\). This
gives \(\pi_k\), and \(\alpha_k(m)=\pi_k(m)/(mD)^k\). \(\square\)

**Lemma (An elementary inequality of Markov type).**

Let \(Q\) be a complex polynomial of degree at most \(k\ge1\). Then
\[
 \max_{[-1,1]}|Q'|\le8k^2\max_{[-1,1]}|Q| ,
\]
and \(\max|Q'|\le(16k^2/L)\max|Q|\) on every interval of length \(L\).

*Proof.* Put \(\|Q\|=\max_{[-1,1]}|Q|\). The function
\(g(w)=Q\bigl(\frac12(w+w^{-1})\bigr)\,w^{-k}\) is holomorphic for
\(|w|>1\), continuous for \(|w|\ge1\), and it has a limit for
\(w\to\infty\). For \(|w|=1\) the number
\(\frac12(w+w^{-1})=\operatorname{Re}w\) lies in \([-1,1]\), so
\(|g(w)|\le\|Q\|\). By the maximum principle, applied to \(g(1/v)\) on the
unit disc, \(|g|\le\|Q\|\) for \(|w|\ge1\). Let \(\rho>1\) and let
\(\mathcal E_\rho\) be the curve of the points \(\zeta=\frac12(w+w^{-1})\)
with \(|w|=\rho\). Then \(|Q|\le\|Q\|\rho^k\) on \(\mathcal E_\rho\). Since
\(\zeta\mp1=(w\mp1)^2/(2w)\),
\[
 |\zeta-1|+|\zeta+1|=\frac{|w-1|^2+|w+1|^2}{2\rho}=\rho+\rho^{-1} ,
\]
and for \(w=\rho e^{i\theta}\) one has
\(\zeta=\frac12(\rho+\rho^{-1})\cos\theta+\frac i2(\rho-\rho^{-1})\sin\theta\).
So \(\mathcal E_\rho\) is the whole ellipse with the foci \(\pm1\) and the
sum of distances \(\rho+\rho^{-1}\). By the maximum principle for \(Q\) the
bound \(|Q|\le\|Q\|\rho^k\) holds inside \(\mathcal E_\rho\) as well. A
point \(x_0\in[-1,1]\) lies inside, because \(|x_0-1|+|x_0+1|=2<\rho+\rho^{-1}\).

Let \(x_0\in[-1,1]\) and let \(\zeta\) be a point of \(\mathcal E_\rho\).
Then \(|\zeta-1|\le|\zeta-x_0|+1-x_0\) and
\(|\zeta+1|\le|\zeta-x_0|+1+x_0\), so
\(|\zeta-x_0|\ge\frac12(\rho+\rho^{-1})-1=(\rho-1)^2/(2\rho)\). So the
closed disc with the centre \(x_0\) and the radius \((\rho-1)^2/(2\rho)\)
lies inside \(\mathcal E_\rho\) or on it, and Cauchy's estimate on this disc
gives
\[
 |Q'(x_0)|\le\frac{2\rho^{k+1}}{(\rho-1)^2}\,\|Q\| .
\]
For \(\rho=1+1/k\) the right side is \(2k^2(1+1/k)^{k+1}\|Q\|\). The numbers
\((1+1/k)^{k+1}\) decrease in \(k\), because the derivative of
\((k+1)\log(1+1/k)\) is \(\log(1+1/k)-1/k<0\), and the first of them is
\(4\). The statement for an interval follows by an affine change of the
variable. \(\square\)

A number \(C\ge1\) is called a Markov constant here if every real
polynomial \(Q\) of degree at most \(k\ge1\) satisfies
\(\max|Q'|\le(2Ck^2/L)\max|Q|\) on every interval of length \(L\). By the
lemma, \(C=8\) is a Markov constant. The inequality of A. A. Markov states
that \(C=1\) is one. Everything below is proved with \(C=8\). The value
\(C=1\) is used only in part 2 of the theorem on the escaping roots, as an
external theorem.

**Lemma (A polynomial bounded at the reciprocals of the integers from M on).**

Let \(C\) be an integer that is a Markov constant. Let \(Q\) be a real
polynomial of degree at most \(k\ge1\), let \(M\ge4Ck^2\) be an integer and
\(\mu\ge0\), and let \(|Q(1/m)|\le\mu\) for every integer \(m\ge M\). Then
\(|Q|\le\frac43\mu\) and \(|Q'|\le\frac83Ck^2M\mu\) on \([0,1/M]\), and for
every integer \(m\ge M\)
\[
 \Bigl|Q\Bigl(\frac1{m+1}\Bigr)-Q\Bigl(\frac1m\Bigr)\Bigr|
 \le\frac{8\,C\,k^2M\,\mu}{3\,m(m+1)} .
\]

*Proof.* On the interval \([0,1/M]\) one has
\(\max|Q'|\le2Ck^2M\max|Q|\). Let \(|Q|\) take its largest value \(\|Q\|\)
on \([0,1/M]\) at \(x_*\). By continuity \(|Q(0)|\le\mu\). Two neighbouring
points of the set \(\{0\}\cup\{1/m:m\ge M\}\) differ by at most
\(1/(M(M+1))\), so there is a point \(s\) of this set with
\(|x_*-s|\le1/(2M(M+1))\). Then
\[
 \|Q\|\le|Q(s)|+|x_*-s|\max|Q'|\le\mu+\frac{2Ck^2M}{2M(M+1)}\|Q\|
 \le\mu+\frac14\|Q\| ,
\]
so \(\|Q\|\le\frac43\mu\). This gives the bound for \(Q'\), and the mean
value theorem gives the last bound, because \(1/m-1/(m+1)=1/(m(m+1))\).
\(\square\)

**Corollary (The normalized traces at two consecutive orders).**

Let \(C\) be an integer that is a Markov constant, and let \(D\ge16\),
\(\varepsilon=4/\sqrt D\), \(k\ge1\) and \(m\ge\max(4Ck^2,n)\). Then
\[
 |\alpha_k(m+1)-\alpha_k(m)|\le\frac{8\,C\,k^2\max(4Ck^2,n)\,\varepsilon^k}{3\,m(m+1)} .
\]

*Proof.* Apply the lemma to \(Q_k\) with \(M=\max(4Ck^2,n)\) and
\(\mu=\varepsilon^k\). The hypothesis holds by the lemma on the norm, at
every order from \(n\) on. \(\square\)

At every order \(m\ge n\) one also has \(|\alpha_k(m)|\le\varepsilon^k\). For
the orders below \(4Ck^2\) this is the bound that will be used.

## The missing tail

**Lemma (The missing tail outside a disc).**

Let \(n\ge3\), \(D\ge2n\), \(m\ge2n^2\), and let \(|h|\ge6(n-2)\). Then
\[
 \tau_m(c)=\sum_{i=0}^{n-2}\Theta_i(m)\frac{h^i}{i!},\qquad
 \Theta_i(m)=\prod_{l=1}^{i}\frac{D(m+n-l)}{Dm+2n-1-l},\qquad
 1\le\Theta_i(m)\le2 ,
\]
and

1. \(\dfrac{18}5\le\dfrac35\,\dfrac{|h|^{n-2}}{(n-2)!}\le|\tau_m(c)|\le\dfrac{14}5\,\dfrac{|h|^{n-2}}{(n-2)!}\);
2. \(\bigl|\log|\tau_{m+1}(c)|-\log|\tau_m(c)|\bigr|\le\dfrac{7n^2}{3m^2}\).

*Proof.* The formula follows from \(c=Dh\), \(N_m-l+1=m+n-l\) and
\(\sigma_m-l=Dm+2n-1-l\). Write a factor of \(\Theta_i\) as
\(\theta_l(m)=(m+a)/(m+b)\) with \(a=n-l\ge2\) and \(b=(2n-1-l)/D\), so
\(0<b<1\) because \(D\ge2n\). Then \(1\le\theta_l(m)\le1+(n-1)/m\), and
\(\Theta_i(m)\le\exp((n-1)(n-2)/m)\le e^{1/2}<2\).

1. For \(i<n-2\) one has
\(\frac{|h|^i}{i!}\le\bigl(\frac{n-2}{|h|}\bigr)^{n-2-i}\frac{|h|^{n-2}}{(n-2)!}
\le6^{-(n-2-i)}\frac{|h|^{n-2}}{(n-2)!}\). So
\[
 \sum_{i<n-2}\Theta_i(m)\frac{|h|^i}{i!}\le\frac25\,\frac{|h|^{n-2}}{(n-2)!}
 \le\frac25\,\Theta_{n-2}(m)\frac{|h|^{n-2}}{(n-2)!},
\]
and \(|\tau_m(c)|\) lies between \(\frac35\) and \(\frac75\) of
\(\Theta_{n-2}(m)|h|^{n-2}/(n-2)!\). Finally
\(|h|^{n-2}/(n-2)!\ge6^{n-2}(n-2)^{n-2}/(n-2)!\ge6\).

2. One has
\(\theta_l(m+1)/\theta_l(m)=1-\frac{a-b}{(m+1+b)(m+a)}\in[1-a/m^2,\,1]\). Since
\(\sum_{l=1}^{n-2}(n-l)<n^2/2\), this gives
\(0\le\Theta_i(m)-\Theta_i(m+1)\le\frac{n^2}{2m^2}\Theta_i(m)\). By part 1
and its proof,
\[
 |\tau_{m+1}(c)-\tau_m(c)|\le\frac{n^2}{2m^2}\sum_i\Theta_i(m)\frac{|h|^i}{i!}
 \le\frac{n^2}{2m^2}\cdot\frac75\cdot\frac53\,|\tau_m(c)| .
\]
So \(|\tau_{m+1}(c)/\tau_m(c)-1|\le\frac{7n^2}{6m^2}\le\frac12\), and
\(|\log|1+y||\le2|y|\) for \(|y|\le\frac12\). \(\square\)

## Escaping roots

**Lemma (The scaled roots outside the disc lie in an annulus).**

Let \(D\ge\max(6400,2n)\) and \(m\ge100n^2\), and let \(c\) be a root of
\(P_m\) with \(|h|\ge6(n-2)\) and \(c\ne0\). Then
\(\frac9{10}\le|z|\le\frac32\).

*Proof.* Here \(\varepsilon=4/\sqrt D\le\frac1{20}\). Let \(\alpha_j\) be
the eigenvalues of \(A_m\), so \(|\alpha_j|\le\varepsilon\). By the lemma on
the tail, or because \(\tau_m=1\) for \(n=2\), \(|\tau_m(c)|\ge1\). By (1),
\[
 (|z|+\varepsilon)^{N_m}\ge|\det(z-A_m)|\ge\det(1-A_m)\ge(1-\varepsilon)^{N_m},
\]
so \(|z|\ge1-2\varepsilon\ge\frac9{10}\). Suppose that \(s=|z|>\frac32\).
Then \(|h|=m|z-1|\le m(s+1)\le\frac53ms\), and by (1) and the lemma on the
tail, or by \(\tau_m=1\) for \(n=2\),
\[
 (s-\varepsilon)^{N_m}\le|\det(z-A_m)|\le(1+\varepsilon)^{N_m}\cdot\frac{14}5\Bigl(\frac53ms\Bigr)^{n-2}.
\]
Since \(1<\frac23s\) one has
\(\frac{s-\varepsilon}{1+\varepsilon}\ge\frac{20s-1}{21}\ge\frac{58}{63}s\).
With \(N_m=(m+1)+(n-2)\) and \(\frac{58}{63}s\ge1.38\) this gives
\[
 1.38^{\,m+1}\le\frac{14}5\,(1.82\,m)^{n-2},\qquad\text{so}\qquad
 0.322\,(m+1)\le1.03+(n-2)\log(1.82\,m).
\]
The function \(0.322\,m-(n-2)\log(1.82\,m)\) increases for
\(m\ge(n-2)/0.322\). At \(m=100n^2\) its value is at least
\(32.2\,n^2-n(5.21+2\log n)>1.03\). This is a contradiction. \(\square\)

**Theorem (No common root outside a disc of radius proportional to D).**

Let \(n\ge2\) be an integer, \(D\ge\max(6400,2n)\) a real number and
\(m\ge100n^2\) an integer.

1. \(P_m\) and \(P_{m+1}\) have no common complex root \(c\) with
   \(|c|\ge\max(40n^2,600)\,D\).
2. If \(1\) is a Markov constant, which is the inequality of A. A. Markov,
   then \(P_m\) and \(P_{m+1}\) have no common complex root \(c\) with
   \(|c|\ge40n^2D\).

*Proof.* For part 1 put \(C=8\) and \(R=\max(40n^2,600)\), for part 2 put
\(C=1\) and \(R=40n^2\). In both cases \(C\) is a Markov constant and
\(R\ge40n^2\). Suppose that \(c\) is a common root with \(|c|\ge RD\). Write
\(N=N_m\) and \(\varepsilon=4/\sqrt D\le\frac1{20}\). Then \(|h|\ge R\). The
orders \(m\) and \(m+1\) are at least \(n\), so the lemma on the norm holds
at both. Put
\[
 z'=1+\frac h{m+1},\qquad w=\frac1z,\qquad t=\log|z|,\qquad
 \vartheta=|1-w|=\frac{|h|}{m|z|},\qquad u=\frac{1-w}{m+1}.
\]
Then \(z'=z(1-u)\). By the lemma on the annulus
\(\frac9{10}\le|z|\le\frac32\). So \(|w|\le\frac{10}9\), and with
\(r=\max(1,|w|)\) and \(x=\varepsilon r\) one has \(x\le\frac1{18}\). Further
\(\vartheta\le1+|w|\le\frac{19}9\), \(|u|\le\frac{19}{9\cdot401}<0.0053\),
\(\frac{N+1}{m+1}\le1.005\), and
\[
 \frac1m=\frac{\vartheta|z|}{|h|}\le\frac{3\vartheta}{2R}\le\frac{3\vartheta}{80n^2}. \tag{2}
\]
Put \(\lambda_m=\log|\tau_m(c)|\) and \(\lambda_{m+1}=\log|\tau_{m+1}(c)|\).
By the lemma on the tail, for \(n\ge3\),
\[
 0\le\lambda_m\le(n-2)\log|h|+1.03,\qquad
 |\lambda_{m+1}-\lambda_m|\le\frac{7n^2}{3m^2}, \tag{3}
\]
and \(\lambda_m=\lambda_{m+1}=0\) for \(n=2\).

*The two equations.* For \(|\zeta|>\varepsilon\) put
\(G_m(\zeta)=\sum_{k\ge1}\frac{\beta_k(m)}k(1-\zeta^{-k})\). The series
converges because \(|\beta_k(m)|\le N\varepsilon^k\). Since
\(\det(\zeta-A_m)=\zeta^N\prod_j(1-\alpha_j/\zeta)\) and
\(\det(1-A_m)=\prod_j(1-\alpha_j)\),
\[
 \log\frac{|\det(\zeta-A_m)|}{\det(1-A_m)}=N\log|\zeta|+\operatorname{Re}G_m(\zeta).
\]
So (1) at the orders \(m\) and \(m+1\) gives
\[
 N\,t+\operatorname{Re}G_m(z)=\lambda_m,\qquad
 (N+1)\log|z'|+\operatorname{Re}G_{m+1}(z')=\lambda_{m+1}. \tag{4}
\]
Here \(|z'|\ge|z|(1-|u|)>\varepsilon\).

*The size of \(t\).* Since \(|1-w^k|\le k\,\vartheta\,r^{k-1}\),
\[
 |G_m(z)|\le N\vartheta\sum_{k\ge1}\varepsilon^kr^{k-1}=\frac{N\vartheta\,\varepsilon}{1-x}
 \le\frac9{170}N\vartheta .
\]
By (2) and (3), and because \(y^{-1}\log y\) and \(y^{-1}\) decrease for
\(y\ge e\),
\[
 \frac{\lambda_m}N\le\frac{3\vartheta}{2}\cdot\frac{(n-2)\log|h|+1.03}{|h|}
 \le\frac{3\vartheta}{80}\cdot\frac{(n-2)\log(40n^2)+1.03}{n^2}
 \le\frac{3\vartheta}{80}\cdot1.25 .
\]
The second step uses \(|h|\ge R\ge40n^2\). The last step holds for
\(n=3,4,5\) by evaluation, where the quotient is at most \(0.88\), and for
\(n\ge6\) because \((n-2)\log(40n^2)/n^2\le\log(40n^2)/n\le1.22\) and
\(1.03/n^2\le0.03\). So the first equation of (4) gives
\[
 |t|\le\Bigl(\frac{3.75}{80}+\frac9{170}\Bigr)\vartheta\le\frac{\vartheta}{10}. \tag{5}
\]

*The difference of the two equations.* Since \(\log|z'|=t+\operatorname{Re}\log(1-u)\),
the difference of the equations (4) is
\[
 t+(N+1)\operatorname{Re}\log(1-u)+\operatorname{Re}\bigl(G_{m+1}(z')-G_m(z)\bigr)
 =\lambda_{m+1}-\lambda_m .
\]
Put \(\gamma_k=\alpha_k(m+1)-\alpha_k(m)\). Then
\(\beta_k(m+1)=(N+1)\alpha_k(m+1)\),
\(\beta_k(m+1)-\beta_k(m)=\alpha_k(m+1)+N\gamma_k\) and
\((N+1)u=(1+\frac{n-1}{m+1})(1-w)\). All series below converge absolutely,
because \(|\alpha_k(m)|\) and \(|\alpha_k(m+1)|\) are at most
\(\varepsilon^k\) and \(\varepsilon|w|/(1-|u|)\le0.0559\). Since
\(1/z'=w/(1-u)\),
\[
 G_{m+1}(z')-G_m(z)=\sum_k\frac{\beta_k(m+1)}k\,w^k\bigl(1-(1-u)^{-k}\bigr)
 +\sum_k\frac{\beta_k(m+1)-\beta_k(m)}k\,(1-w^k)
\]
\[
 =S_1-\frac{n-1}{m+1}(1-w)S_2+N\,S_3-S_4 ,
\]
with
\[
 S_1=\sum_k\alpha_k(m+1)\Bigl(\frac{1-w^k}k-(1-w)w^k\Bigr),\qquad
 S_2=\sum_k\alpha_k(m+1)\,w^k,
\]
\[
 S_3=\sum_k\frac{\gamma_k}k(1-w^k),\qquad
 S_4=\sum_k\frac{\beta_k(m+1)}k\,w^k\bigl((1-u)^{-k}-1-ku\bigr).
\]
Also
\((N+1)\operatorname{Re}\log(1-u)=-(1+\frac{n-1}{m+1})\operatorname{Re}(1-w)+E_3\)
with \(E_3=(N+1)\operatorname{Re}(\log(1-u)+u)\). Finally
\(\vartheta^2=1-2\operatorname{Re}w+e^{-2t}\), so
\[
 t-\operatorname{Re}(1-w)=-\frac{\vartheta^2}2+E_1,\qquad
 E_1=\frac{e^{-2t}-1+2t}2 .
\]
Together,
\[
 \frac{\vartheta^2}2=E_1-\frac{n-1}{m+1}\operatorname{Re}(1-w)+E_3
 +\operatorname{Re}S_1-\frac{n-1}{m+1}\operatorname{Re}\bigl((1-w)S_2\bigr)
 +N\operatorname{Re}S_3-\operatorname{Re}S_4-(\lambda_{m+1}-\lambda_m). \tag{6}
\]
The terms that are linear in \(1-w\) with a coefficient of the order \(1\)
have cancelled: in \(E_1\), and in \(S_1\), where
\[
 \frac{1-w^k}k-(1-w)w^k=\frac{(1-w)^2}k\sum_{j=0}^{k-1}w^j\sum_{i=0}^{k-j-1}w^i
\]
has absolute value at most \(\frac{k+1}2\vartheta^2r^{k-1}\).

*The eight terms.* Each term on the right of (6) is at most a small multiple
of \(\vartheta^2\).

1. \(0\le E_1\le t^2e^{2|t|}\le\frac94t^2\le0.0225\,\vartheta^2\), by
   \(0\le e^{-y}-1+y\le\frac12y^2e^{|y|}\), \(|t|\le\log\frac32\) and (5).
2. \(\frac{n-1}{m+1}|\operatorname{Re}(1-w)|\le\frac{(n-1)\vartheta}m
   \le\frac{3(n-1)}{80n^2}\vartheta^2\le0.0094\,\vartheta^2\), by (2).
3. \(|E_3|\le\frac{(N+1)|u|^2}{2(1-|u|)}
   =\frac{N+1}{m+1}\cdot\frac{\vartheta^2}{2(m+1)(1-|u|)}\le0.0013\,\vartheta^2\).
4. \(|S_1|\le\frac{\vartheta^2}2\sum_k(k+1)\varepsilon^kr^{k-1}
   =\frac{\vartheta^2}2\cdot\frac{\varepsilon(2-x)}{(1-x)^2}
   \le\frac1{20}\bigl(\frac{18}{17}\bigr)^2\vartheta^2\le0.0561\,\vartheta^2\).
5. \(\frac{n-1}{m+1}\,\vartheta\,|S_2|\le\frac{(n-1)\vartheta}m\cdot\frac x{1-x}
   \le0.0094\cdot\frac1{17}\,\vartheta^2\le0.0006\,\vartheta^2\).
6. \(N|S_3|\le N\vartheta\sum_k|\gamma_k|r^{k-1}\). Let \(K\) be the largest
   integer with \(4CK^2\le m\), so \(K\ge1\) and \(K>\sqrt{m/(4C)}-1\). For
   \(k\le K\) the corollary applies with this \(C\), and
   \(\max(4Ck^2,n)\le4Ck^2+n\). With
   \(\sum_{k\ge1}k^4x^{k-1}=\frac{1+11x+11x^2+x^3}{(1-x)^5}\le2.19\) and
   \(\sum_{k\ge1}k^2x^{k-1}=\frac{1+x}{(1-x)^3}\le1.26\) for \(x\le\frac1{18}\),
   and with (2) in the form \(\vartheta/m\le3\vartheta^2/(2R)\),
   \[
    N\vartheta\sum_{k\le K}|\gamma_k|r^{k-1}
    \le\frac{N\vartheta}{m(m+1)}\cdot\frac{8C}3\,\varepsilon\,(4C\cdot2.19+1.26\,n)
    \le1.005\cdot\frac{C\,(8.76\,C+1.26\,n)}{5R}\,\vartheta^2 .
   \]
   For \(C=1\) and \(R=40n^2\) the right side is
   \(\frac{1.005}{200}\cdot\frac{8.76+1.26n}{n^2}\vartheta^2\le0.0142\,\vartheta^2\).
   For \(C=8\) and \(R=\max(40n^2,600)\) it is
   \(1.608\,(70.08+1.26\,n)\,\vartheta^2/R\), which is \(0.1946\,\vartheta^2\)
   for \(n=2\), \(0.1980\,\vartheta^2\) for \(n=3\) and at most
   \(0.1888\,\vartheta^2\) for \(n\ge4\), where \(R=40n^2\) and the
   expression decreases in \(n\).

   For \(k>K\) use \(|\gamma_k|\le2\varepsilon^k\). By (2),
   \(\vartheta\le\frac{3m}{2R}\vartheta^2\). With \(N\le1.005\,(m+1)\le1.0076\,m\),
   \(\varepsilon\le\frac1{20}\), \(1/(1-x)\le\frac{18}{17}\) and
   \(x^K\le18^{-K}<18^{\,1-\sqrt{m/(4C)}}\),
   \[
    N\vartheta\sum_{k>K}2\varepsilon^kr^{k-1}=N\vartheta\,\frac{2\varepsilon x^K}{1-x}
    \le\frac{0.1601}R\,m^2\,18^{\,1-\sqrt{m/(4C)}}\,\vartheta^2 .
   \]
   The function \(m^2\,18^{-\sqrt{m/(4C)}}\) decreases for \(m\ge62\) in
   both cases. At \(m=400\) the right side is at most \(10^{-9}\vartheta^2\)
   for \(C=1\) and \(R\ge160\), and at most \(0.029\,\vartheta^2\) for
   \(C=8\) and \(R\ge600\).
7. The coefficients of the power series of \((1-u)^{-k}-1-ku\) in \(u\) are
   positive, so
   \(|(1-u)^{-k}-1-ku|\le(1-|u|)^{-k}-1-k|u|\le\frac{k(k+1)}2|u|^2(1-|u|)^{-k-2}\)
   by Taylor's formula for a real variable. So with
   \(x'=x/(1-|u|)\le0.0559\),
   \[
    |S_4|\le\frac{(N+1)|u|^2}{(1-|u|)^2}\sum_k\frac{k+1}2x'^k
    \le\frac{1.005\,\vartheta^2}{401}\cdot1.011\cdot\frac{x'}{(1-x')^2}\le0.0002\,\vartheta^2 .
   \]
8. \(|\lambda_{m+1}-\lambda_m|\le\frac{7n^2}{3m^2}
   \le\frac{7n^2}3\bigl(\frac{3\vartheta}{80n^2}\bigr)^2\le0.0004\,\vartheta^2\)
   for \(n\ge3\), by (3) and (2), and it is \(0\) for \(n=2\).

The bounds for the terms 1 to 5, 7 and 8 add up to \(0.0905\,\vartheta^2\).
With term 6 the sum is at most \(0.1048\,\vartheta^2\) in part 2 and at
most \(0.3175\,\vartheta^2\) in part 1. So (6) gives
\(\frac12\vartheta^2\le0.32\,\vartheta^2\), hence \(\vartheta=0\), \(z=1\)
and \(c=0\). This contradicts \(|c|\ge RD\). \(\square\)

Part 1 is proved without an external theorem. Part 2 rests on the
inequality of Markov with its sharp constant, and it improves the radius
only for \(n=2\) and \(n=3\), from \(600D\) to \(160D\) and \(360D\).
Nothing below uses part 2.

The bound for \(\gamma_k\) of the order \(m^{-2}\) is needed in term 6. With
a bound of the order \(m^{-1}\) the term would be of the order
\(\varepsilon\vartheta\), which is not small against \(\vartheta^2\) when
\(|h|\) stays bounded and \(m\) grows. In two variables the corresponding
term is of the order \(\vartheta^2\) because there \(t\) is of the order
\(\vartheta^2\). In \(n\ge3\) variables \(t\) is of the order
\(m^{-1}\log|h|\), which is why (6) compares the logarithms of the
determinants themselves and not their quotients by \(N\) and \(N+1\).

## A bounded disc

Put
\[
 I(h)=\sum_{k\ge0}\frac{h^k}{(k+n-1)!}
 =\frac{e^h-\sum_{j=0}^{n-2}h^j/j!}{h^{n-1}}
 =\frac1{(n-2)!}\int_0^1(1-s)^{n-2}e^{sh}\,ds .
\]
The third expression follows from
\(\int_0^1(1-s)^{n-2}s^k\,ds=k!\,(n-2)!/(k+n-1)!\). It shows that
\(I(h)>0\) for real \(h\). Comparing coefficients gives
\[
 h\,I'=(h-n+1)\,I+\frac1{(n-2)!},\qquad\text{and then}\qquad
 h^2I''=h\,I+(h-n)\,h\,I' .
\]
So at a zero \(h_0\) of \(I\), which is not real,
\[
 h_0I'(h_0)=\frac1{(n-2)!},\qquad h_0^2I''(h_0)=\frac{h_0-n}{(n-2)!}. \tag{7}
\]
For \(k\ge0\) put
\[
 s_1(k)=\sum_{j=0}^{k-1}\Bigl(j+\frac{n-1-j}D\Bigr)
 =\Bigl(1-\frac1D\Bigr)\frac{k(k-1)}2+\frac{(n-1)k}D,\qquad
 s_2(k)=\frac12\sum_{j=0}^{k-1}\Bigl(j^2-\frac{(n-1-j)^2}{D^2}\Bigr),
\]
\[
 A_D(h)=-\sum_k s_1(k)\frac{h^k}{(k+n-1)!}
 =-\Bigl(1-\frac1D\Bigr)\frac{h^2I''(h)}2-\frac{n-1}D\,h\,I'(h),\qquad
 B_D(h)=\sum_k\Bigl(\frac{s_1(k)^2}2-s_2(k)\Bigr)\frac{h^k}{(k+n-1)!}.
\]

**Lemma (The normalized moment in a bounded disc).**

In this section the letter \(C\) denotes the number defined in the lemma
and no longer a Markov constant. For \(0\le k\le m\) put
\(u_k(m)=\prod_{j=0}^{k-1}\dfrac{1-j/m}{1+(n-1-j)/(Dm)}\), and
\(M_m(h)=\sum_{k=0}^m u_k(m)\dfrac{h^k}{(k+n-1)!}\). Then
\[
 P_m(Dh)=\frac{N_m!\,(q_m)_m}{m!}\,M_m(h),\qquad 0\le u_k(m)\le1 ,
\]
and for every \(R>0\) the number
\(C=384\sum_{k\ge0}(n+k)^{10}R^k/(k+n-1)!\) satisfies, for every real
\(D\ge2\), every integer \(m\ge1\) and every \(|h|\le R\),
\[
 \Bigl|M_m(h)-I(h)-\frac{A_D(h)}m-\frac{B_D(h)}{m^2}\Bigr|\le\frac C{m^3},
 \qquad|B_D(h)|\le C .
\]

*Proof.* The coefficient of \(c^{\,i}\) in \(P_m\) is
\(\binom{N_m}{m-i}(q_m)_{m-i}\), and
\((q_m)_{m-i}\prod_{j<i}(Dm+n-1-j)=(q_m)_m\) because \(Dm+n-1=q_m+m-1\). This
gives the first formula. For \(j<k\le m\) the factor of \(u_k(m)\) with the
index \(j\) has a denominator that is at least \(1-j/(Dm)\ge\frac12\), and
it is at most \(1\) because \(j/m\ge j/(Dm)\).

Put \(L=n+k\), \(a_j=(n-1-j)/D\) and \(y=L^2/m\). First let \(y\le\frac14\).
Then \(k<L\le\frac12\sqrt m\le m\), so \(u_k(m)\) is defined. For \(j<k\)
one has \(j/m\le\frac18\) and \(|a_j|/m\le\frac1{16}\), since
\(L\le\frac12L^2\) and \(|a_j|\le\frac12L\). With
\(|\log(1+\xi)-\xi+\frac12\xi^2|\le0.4\,|\xi|^3\) for \(|\xi|\le\frac18\),
\[
 \log u_k(m)=-\frac{s_1(k)}m-\frac{s_2(k)}{m^2}+\rho,\qquad
 |\rho|\le0.4\,k\,\frac{L^3+L^3/8}{m^3}\le\frac{0.45\,y^3}{L^2}\le0.12\,y^3 ,
\]
and \(|s_1(k)|\le\frac32L^2\), \(|s_2(k)|\le\frac12L^3\). Write
\(v_1=-s_1(k)/m\), \(v_2=-s_2(k)/m^2\) and \(v=v_1+v_2+\rho\). Then
\(|v_1|\le1.5\,y\), \(|v_2|\le\frac12y^2/L\le\frac14y^2\) and
\(|v|\le1.57\,y\le0.4\). The number in question is
\(e^v-1-v_1-v_2-\frac12v_1^2=\rho+\frac12(v_2+\rho)(2v_1+v_2+\rho)+(e^v-1-v-\frac12v^2)\),
and its three parts are at most \(0.12\,y^3\),
\(\frac12\cdot0.28\,y^2\cdot3.07\,y\) and \(\frac16|v|^3e^{|v|}\le0.97\,y^3\).
So
\[
 \Bigl|u_k(m)-1+\frac{s_1(k)}m-\frac{s_1(k)^2/2-s_2(k)}{m^2}\Bigr|\le4y^3=\frac{4L^6}{m^3}.
\]
Now let \(y>\frac14\), so \(1<64L^6/m^3\). The three terms
\(1-s_1(k)/m+(s_1(k)^2/2-s_2(k))/m^2\) have absolute value at most
\(1+\frac32L^2+\frac98L^4+\frac12L^3\le5L^4\), and \(|u_k(m)|\le1\) for
\(k\le m\), while for \(k>m\) the polynomial \(M_m\) has no term. So in every
case the terms with the index \(k\) differ by at most
\(384L^{10}R^k/((k+n-1)!\,m^3)\). The bound for \(B_D\) follows from
\(|s_1^2/2-s_2|\le\frac98L^4+\frac12L^3\). \(\square\)

**Proposition (No common root in a bounded disc at large orders).**

Let \(n\ge2\) and \(R>0\), let \(C(n,R)\) be the number \(C\) of the lemma,
and put
\[
 m_1(n,R)=48\,(n-2)!\;C(n,R)
 =18432\,(n-2)!\sum_{k\ge0}\frac{(n+k)^{10}R^k}{(k+n-1)!}.
\]
For every real \(D\ge2\) and every integer \(m\ge m_1(n,R)\) the polynomials
\(P_m\) and \(P_{m+1}\) have no common complex root \(c\) with \(|c|\le RD\).

*Proof.* Let \(c\) be a common root at the order \(m\) with \(|h|\le R\), and
write \(C=C(n,R)\). Then \(M_m(h)=M_{m+1}(h)=0\). The difference of the two
expansions gives
\[
 \frac{|A_D(h)|}{m(m+1)}\le\frac{(2m+1)\,C}{m^2(m+1)^2}+\frac{2C}{m^3},
 \qquad\text{so}\qquad|A_D(h)|\le\frac{6C}m ,
\]
and then \(M_m(h)=0\) gives \(|I(h)|\le8C/m^2\).

Put \(\kappa=1/(n-2)!\) and \(\delta=1/D\le\frac12\). Inserting the two
equations for \(hI'\) and \(h^2I''\) into the formula for \(A_D\) gives
\[
 A_D=a_0+a_1\,I,\qquad
 a_0(h)=-\frac\kappa2\bigl((1-\delta)(h-n)+2(n-1)\delta\bigr),
\]
\[
 a_1(h)=-\frac{1-\delta}2\bigl(h+(h-n)(h-n+1)\bigr)-(n-1)\,\delta\,(h-n+1).
\]
For \(|h|\le R\) one has
\(|a_1(h)|\le\frac12\bigl(R+(R+n-1)(R+2n-1)\bigr)\le(R+2n)^2\). The terms
with \(k=0,1,2\) of the series for \(C\) give
\[
 \frac C\kappa\ge384\,\bigl(n^9+n^8R+n^7R^2\bigr)\ge384\,(R+2n)^2 . \tag{8}
\]
Now let \(m\ge m_1(n,R)=48\,C/\kappa\). Then \(6C/m\le\kappa/8\), and by (8)
\[
 \frac{8C}{m^2}\le\frac{\kappa^2}{288\,C}\le\frac{\kappa}{288\cdot384\,(R+2n)^2}.
\]

*First case: \(|\operatorname{Im}h|\le1\).* Write \(h=x+iy\). For
\(0\le s\le1\) one has
\(\operatorname{Re}e^{sh}=e^{sx}\cos(sy)\ge e^{-sR}\cos1\), and
\((1-s)^{n-2}\ge e^{-2(n-2)s}\) for \(s\le\frac12\), because
\(\log(1-s)\ge-2s\) there. So by the integral for \(I\)
\[
 |I(h)|\ge\operatorname{Re}I(h)\ge\kappa\cos1\int_0^{1/2}e^{-(R+2n)s}\,ds
 =\kappa\cos1\,\frac{1-e^{-(R+2n)/2}}{R+2n}\ge\frac{2\kappa}{5\,(R+2n)},
\]
since \(R+2n\ge4\) and \((1-e^{-2})\cos1>0.46\). This is larger than the
bound for \(8C/m^2\), a contradiction.

*Second case: \(|\operatorname{Im}h|>1\).* The imaginary part of \(a_0(h)\)
is \(-\frac\kappa2(1-\delta)\operatorname{Im}h\), so \(|a_0(h)|>\kappa/4\).
But
\[
 |a_0(h)|\le|A_D(h)|+|a_1(h)|\,|I(h)|\le\frac\kappa8+\frac{\kappa}{288\cdot384}<\frac\kappa4 ,
\]
a contradiction. \(\square\)

At a zero \(h_0\) of \(I\) the first correction is
\[
 A_D(h_0)=a_0(h_0)=\frac{n(D-3)+2-(D-1)\,h_0}{2D\,(n-2)!},
\]
and the proof uses that its imaginary part is a multiple of
\(\operatorname{Im}h_0\), while \(I\) has no zero near the real axis. The
order \(m_1(n,R)\) is explicit and very large: \(C(n,R)\ge384\,I(R)\), and
\(I(R)\) grows like \(e^R/R^{\,n-1}\). For \(n=3\) and \(R=600\) the order
\(m_1\) has 288 digits. The reason is that the lemma bounds the remainder
term by term, with the size \(e^{|h|}\) of the largest terms, while
\(|I(h)|\) at the points in question is far smaller. The next section
compares the determinants instead, as for the escaping roots, and gets an
order of polynomial size for \(D\ge\max(6400,2n)\).
The limit \(I(h)\) of \(M_m(h)=\Lambda_n(f^m)/(Dm+n-1)!\) is the case of
the present family of the radial theorem of Long and Le Blanc
([Hexagon 2612.00058v3](https://hexagonmath.org/pdf/2612.00058v3), Theorem
2.1), which treats every polynomial with the top form \(S^D\) at a fixed
polynomial. The proposition adds the first correction at the zeros of the
limit, for two consecutive orders, and it is uniform in \(D\) and in the
disc.

## The disc through the determinants

This section treats the disc \(|c|\le R_nD\), \(R_n=\max(40n^2,600)\), by
the determinants. The order from which it excludes a common root is a
polynomial in \(n\). Throughout the section \(D\ge\max(6400,2n)\) is a real
number, \(\varepsilon=4/\sqrt D\le\frac1{20}\), \(\delta=1/D\), the Markov
constant is \(8\), \(M_k=\max(32k^2,n)\), and \(Q_k\) is the polynomial with
\(\alpha_k(m)=Q_k(1/m)\), with \(Q_0=1\). The letter \(t\) denotes \(|h|\)
in this section, and no longer \(\log|z|\).

*The trace polynomials.* Let \(k\ge1\). The lemma on the reciprocals with
\(\mu=\varepsilon^k\), and the definition of a Markov constant applied to
\(Q_k'\), which is a real polynomial of degree at most \(k-1\), give on
\([0,1/M_k]\)
\[
 |Q_k|\le\frac43\varepsilon^k,\qquad|Q_k'|\le\frac{64}3k^2M_k\,\varepsilon^k,\qquad
 |Q_k''|\le\frac{1024}3k^4M_k^2\,\varepsilon^k . \tag{9}
\]

*The functions of \(h\).* For a complex number \(h\), an integer \(k\ge0\)
and a real \(x\ge0\) with \(|h|x<1\) put
\[
 g_k(x)=h\int_0^1(1+hxs)^{-k-1}\,ds,\qquad F_k(x)=(1+(n-1)x)\,g_k(x).
\]
For \(x>0\) one has \(g_0(x)=\operatorname{Log}(1+hx)/x\) and
\(g_k(x)=(1-(1+hx)^{-k})/(kx)\) for \(k\ge1\). Differentiation under the
integral gives \(F_k(0)=h\) and \(F_k'(0)=(n-1)h-\frac{k+1}2h^2\). Let \(m\)
be an integer with \(m\ge100\,t\) and \(m\ge1000\,n\), and put
\(\omega=\frac{100}{99}\) and \(\nu=1.001\). For \(0\le x\le1/m\) and
\(0\le s\le1\) one has \(|1+hxs|\ge\frac{99}{100}\) and
\(1+(n-1)x\le\nu\). So on \([0,1/m]\)
\[
 |g_k|\le t\,\omega^{k+1},\qquad|g_k'|\le\frac{k+1}2\,t^2\omega^{k+2},\qquad
 |g_k''|\le\frac{(k+1)(k+2)}3\,t^3\omega^{k+3}, \tag{10}
\]
and, with \(F_k'=(n-1)g_k+(1+(n-1)x)g_k'\) and
\(F_k''=2(n-1)g_k'+(1+(n-1)x)g_k''\),
\[
 |F_k|\le\nu\,t\,\omega^{k+1},\quad
 |F_k'|\le(n-1)\,t\,\omega^{k+1}+\nu\frac{k+1}2\,t^2\omega^{k+2},\quad
 |F_k''|\le(n-1)(k+1)\,t^2\omega^{k+2}+\nu\frac{(k+1)(k+2)}3\,t^3\omega^{k+3}.
\]

*The logarithm of the determinant.* For an integer \(m\ge n\) with \(m>t\)
and \(z=1+h/m\) with \(|z|>\varepsilon\) put
\[
 \ell_m(h)=N_m\operatorname{Log}z+\sum_{k\ge1}\frac{\beta_k(m)}k\,(1-z^{-k})
 =\sum_{k\ge0}Q_k\Bigl(\frac1m\Bigr)F_k\Bigl(\frac1m\Bigr). \tag{11}
\]
The series converges because \(|\beta_k(m)|\le N_m\varepsilon^k\). The two
forms agree because \(N_m=m\,(1+(n-1)/m)\) and
\(\beta_k(m)=N_mQ_k(1/m)\). As in the proof of the theorem on the escaping
roots,
\[
 e^{\ell_m(h)}=V_m(h),\qquad V_m(h)=\frac{\det(z-A_m)}{\det(1-A_m)} . \tag{12}
\]
By (1), \(V_m(h)=\tau_m(c)\) at a root \(c=Dh\) of \(P_m\). By the lemma on
the matrix \(V_m(h)=H_m(Dh)/H_m(0)\), and \(\tau_m(c)\) consists of the
terms of this polynomial of degree at most \(n-2\) in \(h\).

*The main term.* Put
\[
 X_D(h)=\frac{1-\delta}2\,h^2-(n-1)(1-2\delta)\,h,\qquad
 \eta_j=\sum_{l=1}^{j}\bigl((n-l)-(2n-1-l)\,\delta\bigr)
 =-\frac{1-\delta}2\,j(j-1)+(n-1)(1-2\delta)\,j,
\]
and \(h_D=\dfrac{n(D-3)+2}{D-1}\), so \(0<h_D<n\). Then
\[
 \sum_{i=0}^{n-2}\bigl(X_D(h)+\eta_i\bigr)\frac{h^i}{i!}
 =\frac{D-1}{2D\,(n-2)!}\,h^{\,n-1}\,(h-h_D). \tag{13}
\]
For (13) write \(e_r=\sum_{i\le r}h^i/i!\), which is \(0\) for \(r<0\). Then
\(\sum_{i\le n-2}i\,h^i/i!=h\,e_{n-3}\) and
\(\sum_{i\le n-2}i(i-1)h^i/i!=h^2e_{n-4}\), so the left side is
\(\frac{1-\delta}2h^2(e_{n-2}-e_{n-4})-(n-1)(1-2\delta)h\,(e_{n-2}-e_{n-3})\).
With \(h\,(e_{n-2}-e_{n-3})=h^{n-1}/(n-2)!\) and
\(h^2(e_{n-2}-e_{n-4})=(h+n-2)\,h^{n-1}/(n-2)!\) it equals
\(\frac{h^{n-1}}{2(n-2)!}\bigl((1-\delta)h-(n-3n\delta+2\delta)\bigr)\).

**Lemma (Every root of the moment polynomial has absolute value at least n D).**

Let \(n\ge2\) and \(m\ge1\) be integers and \(D\ge1\) a real number. Every
complex root \(c\) of \(P_m\) satisfies \(|c|\ge nD\).

*Proof.* This is the argument of the theorem of Eneström and Kakeya. Let
\(b_i\) be the coefficient of \(c^{\,i}\) in \(P_m\), so
\(b_i=\binom{N_m}{m-i}(q_m)_{m-i}>0\). For \(0\le i<m\)
\[
 \frac{b_i}{b_{i+1}}=\frac{(n+i)(Dm+n-1-i)}{m-i}\ge D\,(n+i)\ge nD ,
\]
because \(Dm+n-1-i\ge D(m-i)\). Put \(r=nD\). Then
\((r-c)P_m(c)=r\,b_0-\sum_{i=1}^{m}(b_{i-1}-r\,b_i)c^{\,i}-b_mc^{\,m+1}\),
where the numbers \(b_{i-1}-r\,b_i\) are not negative. For \(|c|<r\) the
subtracted terms together have absolute value less than
\(\sum_{i=1}^{m}(b_{i-1}-r\,b_i)r^i+b_mr^{m+1}=r\,b_0\). So
\(P_m(c)\ne0\). \(\square\)

**Lemma (Three sum rules for the trace polynomials).**

The three series below converge absolutely, and
\[
 \sum_{k\ge1}Q_k(0)=0,\qquad\sum_{k\ge1}k\,Q_k(0)=-\frac1D,\qquad
 \sum_{k\ge1}Q_k'(0)=-\frac{2(n-1)}D .
\]
So for every complex number \(h\)
\[
 \sum_{k\ge0}Q_k(0)F_k(0)=h,\qquad\sum_{k\ge0}(Q_kF_k)'(0)=-X_D(h). \tag{14}
\]

*Proof.* The series converge absolutely by (9) at \(x=0\). Let \(m\ge n\).
Let \(\lambda_j\) be the eigenvalues of \(J_m\), which are the roots of
\(H_m\), and \(\alpha_j=1+\lambda_j/(mD)\) the eigenvalues of \(A_m\). Then
\(|\alpha_j|\le\varepsilon<1\) and \(1/(1-\alpha_j)=-mD/\lambda_j\), so
\[
 \sum_{k\ge1}\beta_k(m)=\sum_j\frac{\alpha_j}{1-\alpha_j}=-mD\sum_j\frac1{\lambda_j}-N_m,\qquad
 \sum_{k\ge1}k\,\beta_k(m)=\sum_j\frac{\alpha_j}{(1-\alpha_j)^2}
 =(mD)^2\sum_j\frac1{\lambda_j^2}+mD\sum_j\frac1{\lambda_j} .
\]
Let \(a_0=(q_m)_{N_m}\), \(a_1=N_m(q_m)_{N_m-1}\) and
\(a_2=\binom{N_m}2(q_m)_{N_m-2}\) be the coefficients of \(1\), \(c\) and
\(c^2\) in \(H_m\). Since \(H_m(c)=a_0\prod_j(1-c/\lambda_j)\),
\[
 \sum_j\frac1{\lambda_j}=-\frac{a_1}{a_0}=-\frac{N_m}{\sigma_m-1},\qquad
 \sum_j\frac1{\lambda_j^2}=\Bigl(\frac{a_1}{a_0}\Bigr)^2-\frac{2a_2}{a_0}
 =\frac{N_m^2}{(\sigma_m-1)^2}-\frac{N_m(N_m-1)}{(\sigma_m-1)(\sigma_m-2)}
 =\frac{N_m\,(q_m-1)}{(\sigma_m-1)^2(\sigma_m-2)} ,
\]
where \(\sigma_m-1-N_m=q_m-1\) was used. Dividing by \(N_m\) gives
\[
 \sum_{k\ge1}\alpha_k(m)=\frac{mD}{\sigma_m-1}-1=-\frac{2(n-1)}{Dm+2n-2},\qquad
 \sum_{k\ge1}k\,\alpha_k(m)=\frac{(mD)^2(q_m-1)}{(\sigma_m-1)^2(\sigma_m-2)}-\frac{mD}{\sigma_m-1} .
\]
As \(m\to\infty\) the first sum tends to \(0\), \(m\) times the first sum
tends to \(-2(n-1)/D\), and the second sum tends to
\(\frac{D-1}D-1=-\frac1D\).

On the other hand \(\alpha_k(m)=Q_k(1/m)\) tends to \(Q_k(0)\), and
\(|\alpha_k(m)|\le\varepsilon^k\). By dominated convergence
\(\sum_kQ_k(0)=0\) and \(\sum_kk\,Q_k(0)=-1/D\). Next,
\(m\,|Q_k(1/m)-Q_k(0)|\le\frac{64}3k^2M_k\varepsilon^k\) for every
\(m\ge n\): for \(m\ge M_k\) by (9) and the mean value theorem, and for
\(n\le m<M_k\) because the left side is at most
\(\frac73M_k\varepsilon^k\). Since \(m\,(Q_k(1/m)-Q_k(0))\) tends to
\(Q_k'(0)\) and \(\sum_kQ_k(0)=0\), dominated convergence gives
\(\sum_kQ_k'(0)=\lim m\sum_k\alpha_k(m)=-2(n-1)/D\).

Finally \(F_k(0)=h\) gives the first formula of (14), and
\((Q_kF_k)'(0)=Q_k'(0)\,h+Q_k(0)\bigl((n-1)h-\frac{k+1}2h^2\bigr)\) gives
\[
 \sum_{k\ge0}(Q_kF_k)'(0)=h\sum_{k\ge1}Q_k'(0)+(n-1)h\Bigl(1+\sum_{k\ge1}Q_k(0)\Bigr)
 -\frac{h^2}2\Bigl(1+\sum_{k\ge1}(k+1)\,Q_k(0)\Bigr)
 =-2(n-1)\delta\,h+(n-1)h-\frac{1-\delta}2\,h^2 ,
\]
which is \(-X_D(h)\). \(\square\)

**Lemma (The logarithm of the determinant at two consecutive orders, to the second order).**

Let \(m\ge10^6\) be an integer with \(m\ge1000\,n\), and let
\(t=|h|\le m/100\). Put
\[
 B_1(n,t)=0.6\,t^2+(72+2.5\,n)\,t,\qquad
 B_2(n,t)=t^3+(200+5n)\,t^2+(8\cdot10^5+8000\,n+40\,n^2)\,t .
\]
Then \(|\ell_m(h)-h|\le B_1(n,t)/m\), and
\(\Delta=\ell_{m+1}(h)-\ell_m(h)\) satisfies
\[
 \bigl|m(m+1)\,\Delta-X_D(h)\bigr|\le\frac{B_2(n,t)}m .
\]

*Proof.* The bounds (10) hold on \([0,1/m]\), which contains \(1/(m+1)\).
Let \(K\) be the largest integer with \(32K^2\le m\), so \(K\ge176\),
\(K+1>\sqrt{m/32}\) and \((K+1)^2\le m\). For \(1\le k\le K\) one has
\(M_k\le m\), so (9) holds on \([0,1/m]\). Put
\(\varrho=\varepsilon\omega\le\frac5{99}\) and
\(\Sigma_p=\sum_{k\ge1}k^p\varrho^k\). Then
\[
 \Sigma_0\le0.0532,\ \Sigma_1\le0.0561,\ \Sigma_2\le0.0620,\ \Sigma_3\le0.0749,\
 \Sigma_4\le0.1037,\ \Sigma_5\le0.1713,\ \Sigma_6\le0.3404,\ \Sigma_8\le2.1377 .
\]

*The terms with \(k>K\).* Here \(32k^2>m\ge n\), so \(M_k=32k^2\). Use only
\(|Q_k(1/m)|\le\varepsilon^k\), \(|Q_k(1/(m+1))|\le\varepsilon^k\) and (9)
at \(x=0\). Each of \(|(Q_kF_k)(1/m)|\), \(|(Q_kF_k)(1/(m+1))|\) and
\(|Q_k(0)F_k(0)|\) is at most \(\frac43\nu\omega\,t\,\varrho^k\), and
\[
 |(Q_kF_k)'(0)|\le\Bigl(\frac{2048}3k^4\,t+\frac43(n-1)\,t+\frac23(k+1)\,t^2\Bigr)\varepsilon^k
 \le700\,k^4\,(t+t^2)\,\varrho^k .
\]
For \(k>K\) the quotient of two consecutive numbers \(k^4\varrho^k\) is at
most \(1.03\,\varrho\), so
\(\sum_{k>K}k^4\varrho^k\le1.06\,(K+1)^4\varrho^{K+1}\le1.06\,m^2\varrho^{\sqrt{m/32}}\).
The number \(m^3\varrho^{\sqrt{m/32}}\) decreases for \(m\ge10^6\) and is
below \(10^{-200}\) there. So the sum over \(k>K\) of these four bounds,
the first three multiplied by \(m(m+1)\), is below \(10^{-190}(t+t^2)/m\).

*The first bound.* By (11) and (14),
\(\ell_m(h)-h=\sum_{k\ge0}\bigl((Q_kF_k)(1/m)-(Q_kF_k)(0)\bigr)\). For
\(k\le K\) the term is at most \(\max|(Q_kF_k)'|/m\), with the maximum over
\([0,1/m]\), and \(|(Q_kF_k)'|\le|Q_k'||F_k|+|Q_k||F_k'|\). With (9) and
\(M_k\le32k^2+n\) the sum of these maxima over \(1\le k\le K\) is at most
\[
 \tfrac{64}3\nu\omega\,t\,(32\Sigma_4+n\Sigma_2)
 +\tfrac43\bigl((n-1)\omega\,t\,\Sigma_0+\tfrac12\nu\omega^2t^2(\Sigma_1+\Sigma_0)\bigr)
 \le(71.6+1.42\,n)\,t+0.075\,t^2 ,
\]
and \(|F_0'|\le1.011\,(n-1)\,t+0.511\,t^2\). Together with the terms with
\(k>K\) this is below \(B_1(n,t)\).

*The second bound.* For a twice differentiable complex function \(G\) on
\([0,1/m]\),
\[
 \Bigl|G\Bigl(\frac1{m+1}\Bigr)-G\Bigl(\frac1m\Bigr)+\frac{G'(0)}{m(m+1)}\Bigr|
 \le\frac{\max|G''|}{m^2(m+1)},
\]
because \(G(\frac1m)-G(\frac1{m+1})-\frac{G'(0)}{m(m+1)}\) is the integral
of \(G'(x)-G'(0)\) over an interval of length \(1/(m(m+1))\), on which
\(|G'(x)-G'(0)|\le\max|G''|/m\). Apply this to \(G=Q_kF_k\) for
\(0\le k\le K\). By (11) and (14),
\[
 m(m+1)\,\Delta-X_D(h)=\sum_{k\ge0}\Bigl(m(m+1)\Bigl((Q_kF_k)\bigl(\tfrac1{m+1}\bigr)-(Q_kF_k)\bigl(\tfrac1m\bigr)\Bigr)
 +(Q_kF_k)'(0)\Bigr),
\]
so its absolute value is at most \(\frac1m\sum_{k\le K}\max|(Q_kF_k)''|\)
plus the terms with \(k>K\). Now
\(|(Q_kF_k)''|\le|Q_k''||F_k|+2|Q_k'||F_k'|+|Q_k||F_k''|\). With (9) and
\(M_k^2\le1024k^4+64nk^2+n^2\) the sums of the three parts over
\(1\le k\le K\) are at most
\[
 \tfrac{1024}3\nu\omega\,t\,(1024\Sigma_8+64n\Sigma_6+n^2\Sigma_4)\le(755600+7530\,n+36\,n^2)\,t ,
\]
\[
 \tfrac{128}3\bigl((n-1)\omega\,t\,(32\Sigma_4+n\Sigma_2)+\tfrac12\nu\omega^2t^2(32(\Sigma_5+\Sigma_4)+n(\Sigma_3+\Sigma_2))\bigr)
 \le(n-1)(143.1+2.68\,n)\,t+(191.8+2.99\,n)\,t^2 ,
\]
\[
 \tfrac43\bigl((n-1)\omega^2t^2(\Sigma_1+\Sigma_0)+\tfrac13\nu\omega^3t^3(\Sigma_2+3\Sigma_1+2\Sigma_0)\bigr)
 \le0.149\,(n-1)\,t^2+0.155\,t^3 ,
\]
and \(|F_0''|\le1.021\,(n-1)\,t^2+0.688\,t^3\). The sum of the four bounds
is at most
\(0.85\,t^3+(191+4.2\,n)\,t^2+(755500+7680\,n+39\,n^2)\,t\). Together with
the terms with \(k>K\) this is below \(B_2(n,t)\). \(\square\)

**Theorem (No common root in the disc at orders of polynomial size).**

Let \(n\ge2\) be an integer, \(D\ge\max(6400,2n)\) a real number and
\(m\ge m_0(n)=2\cdot10^6\,n+100\,n^4\) an integer. Then \(P_m\) and
\(P_{m+1}\) have no common complex root \(c\) with
\(|c|\le\max(40n^2,600)\,D\).

*Proof.* Suppose that \(c\) is such a root and put \(t=|h|\). By the lemma
on the absolute value of the roots \(t\ge n\). Also
\(t\le R_n\le m_0(n)/1000\): for \(n\le49\) because
\(40n^2+600\le2000\,n\), and for \(n\ge50\) because
\(40n^2+600\le\frac1{10}n^4\). And \(m\ge10^6\) and \(m\ge1000\,n\). So the
last lemma applies at \(h\), and \(|z|\ge\frac{99}{100}\) at both orders. By
(1) and (12) at the two orders, \(V_m(h)=\tau_m(c)\) and
\(V_{m+1}(h)=\tau_{m+1}(c)\), and \(V_{m+1}(h)=e^\Delta V_m(h)\).

By the proof of the lemma on the tail, for \(i\le n-2\)
\[
 1\le\Theta_i(m)\le e^{(n-1)(n-2)/m}\le1+\frac{1.01\,n^2}m\le1.01 . \tag{15}
\]
For \(n=2\) this is \(\Theta_0=1\).

*First case: \(t<n+1\), \(|\operatorname{Im}h|<1\) and
\(\operatorname{Re}h>0\).* Then
\(\operatorname{Re}h>\sqrt{t^2-1}\ge\sqrt3\) and
\(t-\operatorname{Re}h<1/(t+\operatorname{Re}h)<0.27\). By the last lemma,
\(\log|V_m(h)|=\operatorname{Re}\ell_m(h)\ge t-0.27-B_1(n,t)/m\). On the
other hand \(|\tau_m(c)|\le e^{n^2/m}e_{n-2}(t)\) by (15), where
\(e_{n-2}(t)=\sum_{i\le n-2}t^i/i!\). And \(e_{n-2}(t)\le\frac12e^t\) for
\(t\ge n-1\): for \(i\le n-2\) put \(i'=2n-3-i\). The \(i'-i\) integers
from \(i+1\) to \(i'\) have the mean \(n-1\), so their product is at most
\((n-1)^{i'-i}\le t^{\,i'-i}\), which says that \(t^i/i!\le t^{i'}/i'!\).
So \(e_{n-2}(t)\) is at most the sum of the terms of \(e^t\) with the
indices from \(n-1\) to \(2n-3\). Hence
\[
 t-0.27-\frac{B_1(n,t)}m\le t-\log2+\frac{n^2}m ,\qquad\text{so}\qquad
 m\le\frac{B_1(n,n+1)+n^2}{0.42} .
\]
This is false, because \(B_1(n,n+1)+n^2\le4.1\,n^2+76\,n+73<0.42\,m_0(n)\).
This case uses only that \(c\) is a root of \(P_m\).

*Second case: all other \(h\).* Then \(|h-h_D|\ge t/(n+1)\). Indeed, if
\(t\ge n+1\) then \(|h-h_D|\ge t-n\ge t/(n+1)\). If
\(|\operatorname{Im}h|\ge1\) and \(t<n+1\) then
\(|h-h_D|\ge1\ge t/(n+1)\). If \(\operatorname{Re}h\le0\) then
\(|h-h_D|\ge t\).

For \(i\le n-2\) put \(\psi_i=m(m+1)\bigl(1-\Theta_i(m+1)/\Theta_i(m)\bigr)\),
and put \(Y=m(m+1)(e^\Delta-1)\). The equation
\(\tau_{m+1}(c)=e^\Delta\tau_m(c)\) says that
\[
 \sum_{i=0}^{n-2}\Theta_i(m)\,\bigl(Y+\psi_i\bigr)\frac{h^i}{i!}=0 .
\]
Write
\(\Theta_i(Y+\psi_i)=(X_D+\eta_i)+(\Theta_i-1)(X_D+\eta_i)+\Theta_i\bigl((Y-X_D)+(\psi_i-\eta_i)\bigr)\)
with \(X_D=X_D(h)\) and \(\Theta_i=\Theta_i(m)\). By (13),
\[
 \frac{D-1}{2D\,(n-2)!}\,t^{\,n-1}\,|h-h_D|
 \le\max_{i\le n-2}\Bigl((\Theta_i-1)\bigl(|X_D|+\eta_i\bigr)+\Theta_i\bigl(|Y-X_D|+|\psi_i-\eta_i|\bigr)\Bigr)
 \sum_{i=0}^{n-2}\frac{t^i}{i!} . \tag{16}
\]
The quantities on the right are bounded as follows.

- \(\sum_{i\le n-2}t^i/i!\le\frac n2\,t^{\,n-2}/(n-2)!\), because \(t\ge n\)
  and the quotient of two neighbouring terms is at most \((n-2)/t\).
- \(0\le\Theta_i-1\le1.01\,n^2/m\) and \(\Theta_i\le1.01\), by (15).
- \(|X_D|\le\frac12t^2+(n-1)t\le1.5\,t^2\). And
  \(0\le\eta_i\le\sum_{l\le n-2}(n-l)\le\frac12n^2\), because each summand
  \(a-b\) of \(\eta_i\), with \(a=n-l\ge2\) and
  \(b=(2n-1-l)\delta\in(0,1)\), lies between \(0\) and \(a\).
- \(|\psi_i-\eta_i|\le n^3/m\). By the proof of the lemma on the tail,
  \(\Theta_i(m+1)/\Theta_i(m)=\prod_{l\le i}(1-d_l)\) with
  \(d_l=\frac{a-b}{(m+1+b)(m+a)}\) and \(a\), \(b\) as before. Since
  \((m+1+b)(m+a)=m(m+1)+(a+b)m+a(1+b)\) and
  \((a+b)m+a(1+b)\le n(m+2)\le(n+1)(m+1)\), the number \(m(m+1)\,d_l\)
  lies between \((a-b)(1-\frac{n+1}m)\) and \(a-b\). And
  \(\sum d_l-\frac12(\sum d_l)^2\le1-\prod(1-d_l)\le\sum d_l\). So
  \(\eta_i-\eta_i\frac{n+1}m-\frac{\eta_i^2}{2m^2}\le\psi_i\le\eta_i\),
  and \(\frac12n^2(n+1)+\frac{n^4}{8m}\le n^3\).
- \(|Y-X_D|\le1.04\,B_2(n,t)/m\). By the last lemma,
  \(|m(m+1)\Delta-X_D|\le B_2(n,t)/m\). Here \(B_2(n,t)/m\le t^2\), because
  \(B_2(n,t)/t^2\le R_n+200+5n+(8\cdot10^5+8000n+40n^2)/n\le m_0(n)\). So
  \(m(m+1)|\Delta|\le2.5\,t^2\) and \(|\Delta|\le10^{-3}\), and
  \(|Y-m(m+1)\Delta|\le m(m+1)|\Delta|^2\le6.25\,t^4/m^2\le0.04\,t^3/m\),
  since \(t\le m/1000\).

Insert these bounds into (16), divide by \(t^{\,n-2}/(n-2)!\), and use
\(\frac{D-1}{2D}\ge0.4999\) and \(|h-h_D|\ge t/(n+1)\):
\[
 0.4999\,\frac{t^2}{n+1}\le\frac n{2m}\Bigl(1.01\,n^2\bigl(1.5\,t^2+\tfrac12n^2\bigr)+1.01\bigl(1.04\,B_2(n,t)+n^3\bigr)\Bigr).
\]
With \(t\ge n\) and \(B_2(n,t)/t^2\le40n^2+45n+8800+8\cdot10^5/n\) this
gives
\[
 m\le1.0003\,(n+1)\bigl(44.1\,n^3+48.3\,n^2+9244\,n+840400\bigr) .
\]
The right side is below \(m_0(n)=100\,n^4+2\cdot10^6\,n\) for every
\(n\ge2\). Indeed the difference is at least
\(55\,n^4-93\,n^3-9300\,n^2+1150000\,n-841000\). Here
\(1150000\,n-841000\ge729000\,n\). And \(9300+93\,n-55\,n^2\) is at most
\(9300\) and is negative for \(n\ge14\), while \(9300\,n^2<729000\,n\) for
\(n\le13\). This contradicts \(m\ge m_0(n)\). \(\square\)

The first lemma of this section holds at every order and for every
\(D\ge1\). The order \(m_0(n)\) is dominated by the constant
\(8\cdot10^5\) in \(B_2\), which comes from the second derivative of
\(Q_k\) through the Markov constant \(8\) applied twice. At the 84 points
with \(m\ge10^6\) of part K of the script,
\(m\,|m(m+1)\Delta-X_D(h)|\le0.67\,(t^3+nt^2+n^2t)\), about a thousandth of
\(B_2(n,t)\). So the least order for which the argument works is much
smaller than \(m_0(n)\). It is not determined here.

## Large orders

**Corollary (Large orders for a large top degree in n variables).**

Let \(n\ge2\) and \(m_0(n)=2\cdot10^6\,n+100\,n^4\).

1. For every real \(D\ge\max(6400,2n)\) and every integer \(m\ge m_0(n)\)
   the polynomials \(P_m\) and \(P_{m+1}\) have no common complex root.
2. For every integer \(D\ge\max(6400,2n)\), every integer \(m\ge m_0(n)\),
   every field \(K\) of characteristic zero and every \(c\in K\), the
   moments \(\Lambda_n(f^m)\) and \(\Lambda_n(f^{m+1})\) of
   \(f=S^D+c\,x_1S^{D-2}\) are not both zero.

*Proof.* 1. Put \(R_n=\max(40n^2,600)\). A common root has \(|c|\le R_nD\)
or \(|c|\ge R_nD\). The first is excluded by the theorem of the last
section, the second by part 1 of the theorem on the escaping roots, since
\(m_0(n)\ge100n^2\). 2. By the lemma on the moment polynomials of the note
on moment windows, a common zero of the two moments is a common root of
\(P_m\) and \(P_{m+1}\), which is algebraic over \(\mathbb Q\). \(\square\)

The proposition on a bounded disc is not used here. It remains the only
statement of this note for \(2\le D<6400\).

## Checks

**Computation (Checks of the identities and of the constants for large orders).**

The script
[flat_top_linear_angular_large_orders.py](flat_top_linear_angular_large_orders.py)
with its [output](flat_top_linear_angular_large_orders.txt) tests the
statements above. It is not part of a proof.

- A, exact: \(\det(c-J_m)=H_m(c)\) for \(2\le n\le5\), five values of
  \(D\) and \(m\le7\), 140 cases.
- B, exact: \(\operatorname{tr}W_m^k/N_m\) is given by a polynomial of
  degree at most \(k\) in \(m\), for \(k\le7\), \(n=2,3,5\) and \(D=7,1600\),
  at 336 values outside the interpolation.
- C, floating point: the identity behind (6), at five random points \(z\) for
  each of three triples \((n,D,m)\). The identity holds for every \(z\) and
  not only at a root. The largest defect is \(7\cdot10^{-15}\).
- D, floating point: the bound of the proof for \(\|A_m\|\),
  \(|\alpha_k(m)|\le\varepsilon^k\) and the bound of the corollary for
  \(k\le10\), at four triples. The norm is about half of \(\varepsilon\), the
  traces are at most \(0.063\,\varepsilon^k\), and the differences are at
  most \(0.0012\) of the bound of the corollary with \(C=1\).
- E, floating point: the constants of the eight terms for both parts of
  the theorem, with the sums \(0.309\) for part 1 and \(0.097\) for part 2;
  the bound for \(\lambda_m/N\) for \(3\le n\le10^5\); and the inequality at
  the end of the lemma on the annulus for \(2\le n\le10^5\). The sums are
  below the sums \(0.3175\) and \(0.1048\) of the proof, because the script
  uses the largest value \(0.8721\) of the quotient in the bound for
  \(\lambda_m/N\) where the proof uses \(1.25\), and unrounded constants.
- F, exact: the greatest common divisor of \(P_m\) and \(P_{m+1}\) modulo the
  prime \(2^{61}-1\) has degree \(0\) at the four triples
  \((n,D,m)=(3,6400,900)\), \((3,6401,901)\), \((4,6400,1600)\),
  \((5,7000,2500)\). This proves coprimality at these four triples and is
  otherwise an illustration.
- G, floating point: \(m\,(M_m(h)-I(h))\) against \(A_D(h)\) at
  \(m=20000\), and the formula for \(A_D\) at a zero of \(I\), for four pairs
  \((n,D)\).
- H, floating point: \(A_D=a_0+a_1I\), the bound for \(a_1\) and the lower
  bounds of the two cases of the proposition, at 2400 points for six
  triples \((n,D,R)\). Then, exactly: the number of digits of \(m_1(n,R)\)
  for five pairs, which is 288 for \((3,600)\) and 303 for \((4,640)\).
- I, exact: the identity (13) in 63 cases; the quotients of the
  coefficients of \(P_m\) and the bound \(nD\), 272 quotients; the two sums
  \(\sum1/\lambda_j\) and \(\sum1/\lambda_j^2\) of the proof of the sum
  rules against the traces of the inverse of \(J_m\) and of its square, 54
  cases. Exact up to the remainders: the three sum rules from the trace
  polynomials \(\pi_k\) for \(k\le9\) at three pairs \((n,D)\), where the
  partial sums differ from \(0\), \(-1/D\) and \(-2(n-1)/D\) by at most
  \(4\cdot10^{-17}\), below the bounds of (9) for the terms with \(k\ge10\).
  Floating point: the two closed forms for \(\sum\alpha_k(m)\) and
  \(\sum k\,\alpha_k(m)\) at three triples, and the least \(|h|/n\) over the
  roots of \(P_m\) at six triples, which is \(1.95\).
- J, floating point: the sums \(\Sigma_p\), the constants of \(B_1\) and
  \(B_2\) coefficient by coefficient, and the inequalities of the two cases
  of the theorem in the disc for \(2\le n\le20000\); the bound for \(m\) of
  the second case is at most \(0.65\,m_0(n)\). Exact: the bounds for
  \(\psi_i\), \(\eta_i\) and \(\Theta_i\) at the order \(m_0(n)\) in 42
  cases.
- K, rational arithmetic with the series truncated: the two bounds of the
  lemma to the second order at 84 points with \(n=2,3,5\),
  \(D=6400,10^6\), \(m=10^6\) and \(m=m_0(n)\) and \(|h|\le40\). The
  quantity \(m|m(m+1)\Delta-X_D|\) is at most \(0.0013\,B_2\) and at most
  \(0.67\,(t^3+nt^2+n^2t)\), and \(m|\ell_m(h)-h|\le0.2\,B_1\).
- L, floating point, an illustration below the order of the theorem: at
  eight roots \(h\) of \(P_m\) with \(m=3000\) and \(n=3,4,5\) the number
  \(m(m+1)(V_{m+1}(h)-\tau_{m+1}(c))\) is within one percent of the right
  side of (13). So \(P_{m+1}\) does not vanish there, by the amount that the
  proof predicts.

The script ran in about seven seconds on 25 December 2026 and reported no
failure.

## What is open

- The orders below \(m_0(n)\) for \(D\ge\max(6400,2n)\), outside the orders
  of the two earlier notes. For a given \(n\) these are the orders in a
  bounded range for every top degree, so infinitely many pairs. In two
  variables the note on the two-moment window has a statement for real
  \(D\ge128(m+1)\), where the roots lie near a circle. An analogue in \(n\)
  variables is not written. With one, the open pairs with
  \(D\ge\max(6400,2n)\) would be finitely many for each \(n\).
- The top degrees below \(\max(6400,2n)\) at the orders above the earlier
  notes. Here only the proposition on a bounded disc applies, and the roots
  outside a disc are not treated.
- The constants are not optimized. The bound \(4/\sqrt D\) for the norm is
  about twice the norm, the sum of the eight terms is \(0.32\) against
  \(\frac12\), and \(B_2\) is about a thousand times the size seen in part K
  of the script.
- For \(n\ge3\) and \(D\ge4\) the target is therefore open at every top
  degree, outside the orders of the two earlier notes and of the corollary.
  For \(D=3\) the note on the two-moment window proves it for \(n\le12\).

## Sources

- C. D. Long and A.-A. Le Blanc, Exponential Periods and Factorial Moments,
  [Hexagon 2612.00058v3](https://hexagonmath.org/pdf/2612.00058v3): the
  radial theorem, Theorem 2.1. It is context and is not used in a proof.
- A. A. Markov, On a question of D. I. Mendeleev (1889): the inequality
  \(\max|Q'|\le k^2\max|Q|\) on \([-1,1]\) for a real polynomial of degree at
  most \(k\). It is used only in part 2 of the theorem, as a known theorem.
  Its statement with the constant \(k^2\) was not read in a source for this
  note.
- P. Borwein and T. Erdélyi, Markov and Bernstein type inequalities on
  subsets of \([-1,1]\) and \([-\pi,\pi]\)
  ([author's copy](https://people.tamu.edu/~terdelyi/papers-online/subsets.pdf)),
  pages 1 and 2, read on 25 December 2026: the paper names the inequality of
  Markov and refers to a textbook for it, without stating the constant.
- The theorem of Eneström and Kakeya on the roots of a polynomial with
  positive coefficients. The lemma on the absolute value of the roots
  repeats its classical proof and does not cite a source for it.
- The two earlier notes of this family, linked at the top.
