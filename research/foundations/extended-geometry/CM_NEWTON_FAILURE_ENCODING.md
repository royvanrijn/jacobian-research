# Encoding a set of split failures in one integer

Use the [degree-seven Dickson Jacobian at \(z=2\)](CM_NEWTON_FRACTIONAL_TERMINATION.md)
and its fixed labels \(r=1,3,5\). The divisibility in the density
argument admits a converse. A pair of coefficients detects all
failed primes in an interval without running a separate Hasse
recursion at each prime.

For each label set
\[
 c_0=1,\quad c_1=0,\qquad
 c_{j+2}=-42j c_{j+1}-2(14j-r)(14j-14+r)c_j .
\]
For \(n\ge 18\) let \(I\) be any subset of the primes
\(p\equiv\pm1\bmod 7\) with \(n+1<p\le 14(n-3)/r\). Set
\(M=\prod_{p\in I}p\).

**Proposition.** The integer
\[
 G_r=\gcd(M,c_n,c_{n+1})
\]
is the product of precisely the primes in \(I\) where label \(r\)
fails.

**Proof.** By (4) of the linked calculation \(c_j=28^j j!u_j\).
Both scaling factors for the tested pair are units at \(p\).
Write \(k=k_r(p)\) as in (2). The bound on \(p\) gives \(k+2\le n\).
For a failure the solution through degree \(p-1\) is proportional
to \(-LH_{r,p}'\), of degree \(k+1\). This part of the first-block
proof needs only \(q=r(14-r)/196\ne0\bmod p\), a smooth center,
\(0<k<p-2\), and the Cartier test, all valid here.

Conversely, if both tested terms vanish modulo \(p\), truncate
the series \(u\) just before degree \(n\) to a polynomial \(U\).
Then \(LU''=qU\) exactly modulo \(p\). The residual has degree
at most \(n-1\), and all its coefficients vanish by (4), including
the last two by the pair of zeros. The polynomial \(V=-U'/q\)
is nonzero since \(U(0)=1\) in the centered variable \(t=z-2\)
and \(LU''=qU\). It satisfies \((LV')'=qV\), vanishes at \(z=2\),
and has degree less than \(p\). At \(z=0\) the coefficient recursion
\((j+1)^2 V_{j+1}=(j+r/14)(j+1-r/14)V_j\) determines the polynomial
from its constant term. Thus \(V\) is a nonzero multiple of the
Hasse polynomial \(H_{r,p}\). The Cartier test gives the failure.
The modulus is squarefree, proving the formula. \(\square\)

On a common interval take \(r=5\) for the upper cutoff. The
ordinary primes are encoded by
\(M/\operatorname{lcm}(G_1,G_3,G_5)\).
For any two squarefree divisors of this same \(M\), gcd gives
intersection, lcm gives union, and division into \(M\) gives
complement. The modulus restriction discards numerator factors
outside the proved range. This is an exact finite encoding and
does not bound the encoded products asymptotically.

Run `python3 verify_cm_newton_failure_encoding.py`
in this directory. The interval endpoints are inclusive.

| \(n\) | Range of split primes | Count | Labels | Products |
|---:|---|---:|---|---|
| 9100 | 9102 to 127358 | 3611 | 1 | 127189 |
| 45440 | 45442 to 127223 | 2409 | 1, 3, 5 | 127189, 1, 1 |

Thus exactly 2408 of the 2409 split primes in the second interval
are ordinary for the whole threefold. This is a finite count only.
