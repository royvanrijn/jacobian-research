# Odd Fourier coefficients of squares of level-one eigenforms

Let \(w\ge 2\) be even, \(S_w=S_w(\mathrm{SL}_2(\mathbb Z))\) and
\(s=\dim S_w\). Normalize \(T_n\) by \(a_1(T_n f)=a_n(f)\), where
\(a_n\) extracts the coefficient of \(q^n\). Write
\[
 G_d=\sum_{\substack{a+b=d\\a,b\ge1}}T_aT_b .
\]

**Theorem HS1 (Odd coefficient basis).**
The \(s\) operators
\(G_3,G_5,\ldots,G_{2s+1}\) form a basis of the rational Hecke algebra
on \(S_w\). For the normalized simultaneous eigenforms \(f_1,\ldots,f_s\),
the matrix
\[
 \big(a_{2i+1}(f_j^2)\big)_{1\le i,j\le s}
\]
is invertible. In particular the squares are linearly independent over
\(\mathbb C\). No assumption on their Hecke fields is needed.

For example, in weight 24 one has \(G_2=1\) and \(G_3=2T_2\).
They are already independent since \(a_1,a_2\) are independent on
\(S_{24}\). The theorem also gives independence of \(G_3,G_5\).

The point of odd indices is that exactly one summand in \(a+b=d\) is
even. Removing a factor of two from that index produces a map which
is invertible modulo two. Putting the factor back costs a \(T_2\)
and a correction divisible by \(2^{w-1}\). The integral factorization
in the proof of [BC1](BUZZARD_CALEGARI.md) keeps the correction small
enough after inverting \(T_2\).

## The coefficient map

Suppose \(s>0\), so \(w\ge12\). Write \(w=4K+2e\), \(e=0,1\).
The lattice \(\Lambda\) of cusp forms with Fourier coefficients in
\(\mathbb Z_2\) in the rational space extended to \(\mathbb Q_2\) has basis
\[
 f^{(j)}=\Delta^j E_4^{K-3j-e} E_6^e,\qquad
 1\le j\le s=\lfloor(K-e)/3\rfloor .
 \tag{1}
\]
Indeed the level-one ring and \(E_6^2=E_4^3-1728\Delta\) give the
spanning set, and the leading terms \(q^j\) give integrality by
successive elimination. Use the usual formulas
\[
 a_m(T_n f)=\sum_{c\mid(m,n)} c^{w-1}a_{mn/c^2}(f),\qquad
 T_m T_n=\sum_{c\mid(m,n)}c^{w-1}T_{mn/c^2}.
 \tag{2}
\]
These preserve \(\Lambda\). In particular all \(T_n\) commute.

Consider the formal series
\[
 R(f)=\sum_{\substack{a,b\ge1\\a\ {\rm odd}}}
                    a_1(T_aT_b f)\,q^{a+2b},\qquad
 \rho(f)=\big([q^{2i+1}]R(f)\big)_{i=1}^{s}.
 \tag{3}
\]
We will show that \(\rho\) takes \(\Lambda\) isomorphically to
\(\mathbb Z_2^s\). The proof uses the total degree of a polynomial in
two independent discriminants.

## A total degree bound modulo two

Until the end of this section work over \(\mathbb F_2\), writing
\[
 X=\Delta(q)=\sum_{n\ge1,\ n\ {\rm odd}} q^{n^2},\qquad Y=\Delta(r).
\]
Here and below the same letters denote polynomials and their
substitutions, which are injective by the leading terms. By (1),
\(f^{(j)}\) reduces to \(X^j\). Formula (2) modulo two is independent
of the weight \(w\ge2\). We may therefore apply it on all positive
powers of \(X\) using the weight \(12k\) for powers through \(X^k\).

For odd \(k\ge1\) put
\[
 F_k(X,Y)=
 \sum_{a,b\ge1\ {\rm odd}}a_1(T_aT_b X^k)\,q^a r^b .
 \tag{4}
\]
This is a symmetric polynomial, with both exponents odd and between
\(1\) and \(k\). Indeed the space \(V_k\) spanned by odd powers
through \(X^k\) is stable under every odd \(T_b\). Use weight \(12k\)
in (1) for the degree bound and (2) for the support on odd exponents
of \(q\). In (4) each coefficient of \(r^b\) for odd \(b\) is \(T_b X^k\), and
likewise with the variables interchanged. Extracting the coordinates
in the first copy of \(V_k\) uses only its first \(k\) Fourier
coefficients, so the resulting coefficients belong to the second
copy. In particular \([Y]F_k=X^k\) and \([X]F_k=Y^k\).

**Lemma HS2 (Total degree).**
For every odd \(k\ge1\),
\[
                       \deg_{\rm total} F_k=k+1 .
 \tag{5}
\]
Consequently \(R(X^j)\) is a monic polynomial in \(X\) of degree
\(2j+1\), involving only odd powers at least three, for every \(j\ge1\).

*Proof.* First observe that for \(j=2^t k\), \(k\) odd, one has
\[
                R(X^j)=F_k(X,X^{2^{t+1}}).
 \tag{6}
\]
Indeed \(X^j=\Delta(q^{2^t})^k\) is supported on indices of exact
two-adic valuation \(t\). In (2) for \(a\) odd only \(b=2^t b'\)
with \(b'\) odd contributes, and the divisors of \((a,b)\) are those
of \((a,b')\). Under (5), the monomial \(XY^k\) uniquely gives the
largest degree in (6). Thus the consequence holds whenever (5) holds
for the odd part of \(j\).

We use the binary digits of an even integer \(u\ge0\). Write
\[
 u=\sum_{i\ge0}(2\alpha_i+4\beta_i)4^i,\qquad
 P_u=T_3^{\sum_i\alpha_i2^i} T_5^{\sum_i\beta_i2^i},
 \qquad \alpha_i,\beta_i\in\{0,1\}.
\]
This is the code of [Nicolas–Serre, §4.1](https://arxiv.org/pdf/1204.1036#page=4).
When multiplying \(P_uP_v=P_z\), a carry in either exponent replaces
two equal contributions to \(z\) by one four times as large. Hence
\(z\ge u+v\).

We prove simultaneously with (5), by induction on odd \(k\), that
\[
 a_1(P_u X^k)=
 \begin{cases}
 0&u>k-1,\\
 1&u=k-1.
 \end{cases}
 \tag{7}
\]
At \(k=1\) both \(T_3,T_5\) kill \(X\), and \(F_1=XY\).

Here are the individual steps for bits 2 and 4. We use
[J.-L. Nicolas, expanded version, (1.1)–(1.2), (2.4)–(2.6)](https://arxiv.org/pdf/2411.12754#page=2)
for the odd squares and Hecke conventions. The recurrences following
[(4.40)](https://arxiv.org/pdf/2411.12754#page=16) and
[(4.71)](https://arxiv.org/pdf/2411.12754#page=24) give
\[
 \sum_{n\ge1}(T_3 X^n)t^n=\frac{Xt^3}{1+Xt^3+X^4t^4},\qquad
 \sum_{n\ge1}(T_5 X^n)t^n=
 \frac{Xt^5}{1+X^2t^2+X^4t^4+Xt^5+X^6t^6}.
\]
The initial values are zero through \(n=p-1\) and \(X\) at \(p\)
for \(p=3,5\), by Proposition 2.1 and squaring. Thus
\(T_3,T_5\) lower the degree by at least 2 and 4, respectively.
The coefficients at degree \(k-2\) and \(k-4\) are
\[
 [x^{k-3}](1+x^4)^{-1},\qquad
 [x^{k-5}](1+x^2)^{-3}=\binom{(k-1)/2}{2}\pmod 2,
\]
with negative indices zero. These read the bits of values 2 and 4
of odd \(k\). If the bit of value \(b=2\) or \(4\) occurs in \(u\),
factor \(P_u=P_{u-b}T_{b+1}\). All powers in \(T_{b+1}X^k\) are odd
and at most \(k-b\). The induction hypothesis gives zero for \(u>k-1\).
At equality only \(X^{k-b}\) can survive, and its coefficient is one
since the bit also occurs in \(k\).

For the remaining case \(8\mid u\), we have \(P_u=P_{u/4}^2\).
To evaluate squares define
\[
 L(f)=\sum_{m\ge1\ {\rm odd}}a_1(T_m^2 f)\,q^m.
\]
For every polynomial \(P\) in \(T_3,T_5\),
\[
                    a_1(P^2 f)=a_1(P L(f)).
 \tag{8}
\]
Indeed expand \(P\) in the odd \(T_m\) by (2). In characteristic two
squaring the operator sum is additive. On the right one may apply
(2) directly to formal series.

The series \(L(X^k)\) vanishes unless \(k\equiv1\bmod8\), since (2)
reads coefficients at odd squares. The key identity for \(h\ge1\) is
\[
                         L(X^{8h+1})=R(X^h).
 \tag{9}
\]
To see this, at an odd index \(m\) sum
\(a_{(m/c)^2}(X^{8h+1})\) over \(c\mid m\). Put \(M=m/c\).
Since \(X^{8h+1}=X\Delta(q^8)^h\), the individual terms for \(M\)
are \(a_{(M^2-n^2)/8}(X^h)\) with \(0<n<M\) odd. The unordered pair
\(\{(M+n)/2,(M-n)/2\}\) has one odd and one even member. Write them
as \(a,2b\). This is a bijection with \(a,b\ge1\), \(a\) odd,
\(a+2b=M\), by \(n=|a-2b|\). The coefficient index becomes \(ab\).
Replacing \(a,b\) by \(ca,cb\) and summing over \(c\) gives precisely
the divisor sum in (2) for (3).

For \(k=8h+1>1\), (6) and (5) for the smaller odd part of \(h\)
show that (9) is monic of degree \(2h+1\) with only odd powers.
Now (8) and the induction hypothesis (7) for these smaller powers
give the desired values according as \(u/4>2h\) or \(u/4=2h\).
If \(k\not\equiv1\bmod8\), equality \(u=k-1\) is impossible here.
This proves (7) at \(k\).

Finally, on \(V_k\) the functionals \(a_1\circ P_u\) for even
\(0\le u\le k-1\) are unit triangular by (7). Extracting the
coefficient of \(X^i\) is therefore a linear combination of these
functionals with \(u\ge i-1\). Applying \(a_1\circ P_u\) and
\(a_1\circ P_v\) to the two factors in (4) gives
\(a_1(P_uP_v X^k)\), by expanding both in odd Hecke operators.
If \(i+j>k+1\), all the terms extracting \(X^iY^j\) have
\(z\ge u+v\ge i+j-2>k-1\), so vanish by (7). The monomial \(XY^k\)
gives equality. This closes the induction. \(\square\)

It follows that \(\rho\) modulo two is invertible. In the basis (1)
the output polynomials have successive degrees \(3,5,\ldots,2s+1\)
and form a basis of the span of those powers of \(X\). Truncation
at the corresponding odd Fourier indices is also invertible since
\(X^i=q^i+\cdots\) and odd powers have only odd indices. Thus
\(\rho\) is an isomorphism over \(\mathbb Z_2\).

## The integral inverse at two

Return to weight \(w\) and characteristic zero. We need the bound
\[
                     2^{w-1}T_2^{-1}\Lambda\subseteq2\Lambda .
 \tag{10}
\]
The input is the block factorization in the proof of
[BC1, Returning to the classical space](BUZZARD_CALEGARI.md#returning-to-the-classical-space).
The Newton polygon by itself would give no such lattice estimate.
That proof applies to every even weight at least 12 with precisely
the parameters \(K,e\) above and classical cut \(d=s\). In the
basis \(64^j f^{(j)}\) it gives the matrix of \(T_2\), including the
\(2^{w-1}f(q^2)\) correction, as
\[
         \mathcal L\,\operatorname{diag}(B_I)\,\mathcal R,
 \qquad \mathcal L,\mathcal R\in\mathrm{GL}_s(\mathbb Z_2),
 \qquad 2^{-\mu_I}B_I\in\mathrm{GL}_{|I|}(\mathbb Z_2).
\]
Here \(\mu_I\) is the mean of the pivot valuations on \(I\) in
[BC1, (11)–(12)](BUZZARD_CALEGARI.md#refining-the-weight-disc)
at the classical specialization. In particular the matrix is invertible.
In BC1 (11) the positive sum for \(i\le s\) counts valuations of at most
\(i\) consecutive positive integers below \(K\), since \(3s+e\le K\).
Counting multiples of each power of two bounds this sum by
\(v_2((i-1)!)+\lfloor\log_2 K\rfloor\). As
\(K\le3s+3<2^{s+3}\), the pivot valuation is at most
\(4i+(i-1)+s+2\le6s+1\). This bounds every \(\mu_I\).
Changing the inverse matrix back to (1) costs at most \(6(s-1)\)
further powers of two in any entry. Its denominators therefore divide
\(2^{12s-5}\) over \(\mathbb Z_2\). Since \(w\ge12s\), (10) follows.

## The odd coefficients

For odd \(d\), commutativity and (2) give the identity
\[
 \frac12 a_1(G_d f)
   =[q^d] R(T_2 f)
       -2^{w-1}\sum_{\substack{a,c\ge1\\a+4c=d}}a_1(T_aT_c f).
 \tag{11}
\]
Indeed pair the two orders of \(a,2b\), then use
\(T_{2b}=T_bT_2-2^{w-1}T_{b/2}\), with \(T_{b/2}=0\) for odd \(b\).
For \(d=3,5,\ldots,2s+1\) the last sums define an integral map
\(B\) from \(\Lambda\) to \(\mathbb Z_2^s\). The matrix of (11) is
\[
             \big(\rho-2^{w-1}B T_2^{-1}\big)T_2 .
\]
The parenthesis is invertible over \(\mathbb Z_2\) by (10) and the
reduction of \(\rho\). Hence these \(s\) functionals are independent
over \(\mathbb Q_2\) and, by rationality of the matrix in (1),
over \(\mathbb Q\) and \(\mathbb C\).

On the rational Hecke algebra the map \(T\mapsto a_1\circ T\) is
injective, since commutation with \(T_n\) then tests every coefficient
of \(Tf\). Its image contains \(a_1,\ldots,a_s\) by (2), a basis of
the cusp dual by (1). Thus the \(G_d\) in (11) give a basis of the
algebra. On each simultaneous eigenform normalized by \(a_1(f)=1\),
the eigenvalue of \(T_n\) is \(a_n(f)\), so \(a_1(G_d f)=a_d(f^2)\).
The simultaneous eigenbasis exists by Petersson self-adjointness in
level one, and any nonzero common eigenvector has nonzero first
coefficient by (2). Evaluating in this basis proves HS1. \(\square\)

## Scope and review

This is an internal written argument. Its integral input is the
specialized matrix factorization in BC1. The proof of the total degree
bound uses the individual Hecke recurrences in the expanded account by Nicolas and
the difference of odd squares in (9). Independent review should check
the simultaneous induction in (5)–(9), the scaling of the inverse in (10)
and the restriction to odd rows in (11). No computation is needed for
the unrestricted statement. No external review, formal verification or
claim of priority is recorded.
