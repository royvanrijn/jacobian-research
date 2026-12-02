# Two prescribed values of one quadratic form with arbitrary exclusions

Let \(Q\) be a fixed primitive positive definite integral binary
quadratic form of discriminant \(d<0\). Fix \(h>0\), a finite set
\(Z\subset\mathbb Z\setminus\{0,h\}\), and a progression
\(n\equiv r\pmod m\), with \(m\ge1\). Suppose that for each
\(p\mid 2dm\) there are \(X_p,Y_p\in\mathbb Z_p^2\) satisfying
\[
 Q(Y_p)-Q(X_p)=h,\qquad Q(X_p)\equiv r\pmod{p^{v_p(m)}}.
 \tag{1}
\]
For every \(\varepsilon>0\), there are
\(\gg_{Q,h,Z,r,m,\varepsilon}X^{1-\varepsilon}\) distinct positive
integers \(n\le X\) in that progression for which \(n,n+h\) are both
represented by \(Q\) and \(n+v\) is represented by no form of
discriminant \(d\) for each \(v\in Z\). If (1) fails, the two positive
positions already cannot occur for \(Q\) in the progression. The
condition depends only on the genus, so the lower bound holds for
each fixed class in that genus, and for its genus-level pattern. This
assertion concerns two positive slots in one form or genus.

For \(m=1\), condition (1) is equivalent to positivity of the
normalized local pair product in the
[genus correlation formula](HEIMRATH_CORRELATION_BRIDGES.md#statement).
At a good odd prime one can choose two units with difference \(h\),
so the local condition holds. At the other primes, any local pair
gives positive intersection measure. Both nonzero values are in
open subsets of the value set by its stability under local square
units. If one value is zero, perturb it by a sufficiently small
nonzero represented value, keeping the other value in its open
subset. Apply absolute convergence of the normalized factors.

Brüdern and Dietmann, Theorem 1.1 and §2, already give the same order
of lower bound for proper twins of a fixed distance by imposing
congruences on their interior positions. Their argument applies
quaternary weak approximation. Here the same inert-prime exclusions
combine with a direct lattice count after differencing the form.
[Brüdern–Dietmann, *On the gaps between values of binary quadratic forms*](https://doi.org/10.1017/S0013091509000285)

## Local exclusions and the difference variable

Write \(Q(z_1,z_2)=a z_1^2+b z_1z_2+c z_2^2\) and put
\[
 S=\begin{pmatrix}2a&b\\b&2c\end{pmatrix},
 \qquad \det S=-d.
\]
For each \(v\in Z\), choose a different odd inert prime \(p_v\)
outside the primes dividing \(2dm\) and exceeding the span of
\(Z\cup\{0,h\}\). The fixed nontrivial quadratic character of the
field \(\mathbb Q(\sqrt d)\) and Dirichlet's theorem in reduced
progressions supply such primes. A value of any form of discriminant
\(d\) has even valuation at \(p_v\) when nonzero, since the good
nonsplit local form is the norm of the unramified quadratic extension
up to multiplication by a unit. Thus
\(n\equiv p_v-v\pmod{p_v^2}\) prevents representation at position
\(v\) in every genus. Both \(p_v-v\) and \(p_v-v+h\) are units,
so both are represented by \(Q\) over \(\mathbb Z_{p_v}\).
[Local inert-prime norm values](HEIMRATH_POISSON_QUADRATIC_FORMS.md#local-densities-at-odd-primes)

Define \(M_0=m\prod_{v\in Z}p_v^2\), and let \(\mathcal P\) be the
prime divisors of \(2dM_0\). At \(p\in\mathcal P\) take \(X_p,Y_p\)
from (1) or from the preceding unit constructions, so that
\(Q(X_p)\equiv p_v-v\pmod{p_v^2}\) at each guard prime. As \(h>0\),
\(U_p=Y_p-X_p\) is nonzero and \(S U_p\ne0\). Set
\[
 e_p=\min_i v_p((S U_p)_i),\qquad b_p=v_p(M_0),\qquad
 g=\prod_{p\in\mathcal P}p^{e_p},
\]
with infinite valuation for a zero coordinate. Choose
\(a_p\ge e_p+\max(1,b_p)\) and let \(M=\prod_{p\in\mathcal P}p^{a_p}\).
Use CRT to fix an integer vector \(A\) congruent to \(X_p\) modulo
\(p^{b_p}\) and a residue vector modulo \(M\) congruent to \(U_p\)
modulo \(p^{a_p}\) for each \(p\in\mathcal P\).

## Counting starts

Take vectors \(U=(u_1,u_2)\) in the box \([B,2B]^2\) in the fixed
residue class modulo \(M\), and require \(\gcd(u_1,u_2)\) to have
no prime factor outside \(\mathcal P\). There are
\[
 \frac{B^2}{M^2}\prod_{p\notin\mathcal P}(1-p^{-2})
       +O_M(B\log B)
 \tag{2}
\]
such vectors. Indeed Möbius inversion tests common divisors \(d_0\)
with \((d_0,M)=1\), and in each coordinate the simultaneous residue
and divisibility conditions give \(B/(Md_0)+O(1)\) choices by CRT.
Summing the errors up to \(d_0\le2B\) and the main-term tail beyond
\(2B\) gives (2). The infinite product is positive.

Every vector in (2) satisfies \(\gcd((SU)_1,(SU)_2)=g\).
The congruence precision fixes the valuations at \(p\in\mathcal P\).
Outside \(\mathcal P\), the matrix \(S\) is invertible modulo
\(p\), and the primitiveness condition excludes a common prime
factor. We seek \(X_1=A+M_0V\) with \(V\in\mathbb Z^2\) such that
\[
 Q(X_1+U)-Q(X_1) = Q(U)+A^T S U+M_0 V^T S U=h.
 \tag{3}
\]
For every \(p\in\mathcal P\), the local equation
\(Q(U_p)+X_p^T S U_p=h\) implies
\(h-Q(U)-A^T S U\equiv0\bmod p^{e_p+b_p}\).
Indeed, replacing \(U_p\) by \(U\) changes both polynomial terms
by multiples of \(p^{a_p}\), while the difference
\((A-X_p)^T S U_p\) is a multiple of \(p^{e_p+b_p}\).
Thus the right side for the linear equation in \(V\) in (3) is
divisible by \(M_0g\).

The coordinates of \(SU/g\) are coprime integers of size \(O_Q(B)\),
and since \(S\) is invertible their maximum absolute value is
\(\gg_{Q,g} B\). After dividing (3) by \(M_0g\), the resulting
integer right side is \(O_{Q,h,M_0,g,A}(B^2)\). Use the coordinate
with larger absolute coefficient as the modulus and solve for the
other coordinate of \(V\) in the least absolute residue class.
Its size is \(O(B)\). The larger coefficient then solves for the
remaining coordinate with size \(O(B)\), too. So each admissible
\(U\) gives a pair \((X_1,X_1+U)\) of size \(O(B)\), and the
pairs are distinct as \(U\) varies.

The number of representations of any positive integer \(n\) by
\(Q\) is \(O_{Q,\eta}(n^\eta)\) for every fixed \(\eta>0\).
Indeed,
\[
 4aQ(x,y)=N_{\mathbb Q(\sqrt d)/\mathbb Q}
                 (2ax+by+y\sqrt d).
\]
The map on coordinates is injective, its image lies in the maximal
order, and the number of integral ideals of norm \(4an\) is at most
the divisor function of \(4an\) by the rational prime factorization
rules in a quadratic field. Each principal ideal has only finitely
many generators with positive norm \(4an\), with a fixed bound given
by the unit group of the imaginary quadratic field. This accounts
for imprimitive representations as well. Hence a fixed \(n\) with
\(0<n\ll B^2\) can arise from at most
\(O_{Q,h,\eta}(B^{4\eta})\) of the pairs above, by bounding
the representations of \(n\) and \(n+h\) separately. The finitely
many pairs with \(Q(X_1)=0\) can be removed.

Every other pair gives \(n=Q(X_1)>0\) in the desired progression,
since \(X_1\equiv A\pmod{M_0}\), and gives the prescribed exclusions.
With \(B\) a sufficiently small fixed multiple of \(\sqrt X\) and
\(\eta=\varepsilon/2\), the number of distinct such starts is
\(\gg X^{1-\varepsilon}\), as claimed.
