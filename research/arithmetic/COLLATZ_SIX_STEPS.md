# A smaller Collatz visitor that needs exactly six extra steps

Write \(E(x)=x/2\), \(O(x)=(3x+1)/2\), and use the shortcut \(T\)
with the applicable parity. For a positive start \(b\) define
\[
 D_b(h)=\min\{d\ge0:T^d y=T^h b,\ 0<y<b\},
\]
with empty minimum infinite. We compare this actual integer test to the
[binary prefix test](COLLATZ_MERGER_TREE.md), which protects lifts at the
original deadline. All words below are in forward order unless explicitly
reversed.

**Theorem (exact delay).** Take
\[
 n\equiv44\pmod{486},\qquad b=(2^n-13)/9,\qquad
 3\le r,\qquad 9r+14\le n,\qquad H=n+r .
\]
Let \(P\) be the next \(r\) parity letters starting at \(T^n b\).
For a word \(U\), let \(F_U\) denote composition of its affine letters
without enforcing parities, and \(j(U)\) its number of odd letters.
The following test uses a formal evaluation at \(-1\):
\[
 j(P)=\max\{j(U): |U|=r,\ F_U(-1)=F_P(-1)\}.                 \tag{1}
\]
If (1) holds, then
\[
                 D_b(h)=h+6\qquad(4\le h\le H).              \tag{2}
\]
Moreover \(b\bmod 2^h\) passes the binary prefix test at every
\(h\le H\). If (1) fails, an explicit smaller integer reaches
\(T^H b\) strictly before \(H\), and the binary test rejects at \(H\).

The arithmetic behind the upper bound in (2) is very short. We have
\(b\equiv11\bmod16\) and \(3^4\mid4b+3\), since
\(4b+3=(2^{n+2}-25)/9\) and \(2^{46}\equiv25\bmod729\),
with \(2^{486}\equiv1\bmod729\). In fact \(3\mid b\), so there is no
smaller visitor to \(b\) itself. Every inverse from \(b\) is a doubling.
For any \(a\ge4\) with \(3^a\mid4b+3\) put
\[
     y_a=2^a(4b+3)/3^a-1.
\]
It is positive and \(y_a<b\), since \(4(2/3)^4<1\). Directly,
\[
 T^a y_a=4b+2,\qquad T^{a+1}y_a=2b+1,\qquad
 T^5(2b+1)=T^4 b=(27b+23)/16.                               \tag{3}
\]
The two last paths use \(OOOEE\) and \(OOEO\), respectively.
Taking \(a=4\) and continuing to date \(h\) proves \(D_b(h)\le h+6\).
The native word through \(n\) is \(OOE O^{n-3}\) and
\[
          T^n b=3^{n-3}-1,\qquad
          T^H b=X+3^{n-3+j(P)}2^{-r},\qquad X=F_P(-1).       \tag{4}
\]
Indeed \(T^4 b+1=3\cdot 2^{n-4}\). In particular \(P\) begins with
\(E\) and \(X\) has reduced denominator \(2^r\), since after the first
halving each further affine step preserves odd numerator.

## The last r steps of a competitor

Write \(h=H\), \(l=j(P)\), \(k=n-1+l\), \(q=T^h b\),
\(g_*=3^k/2^h\). Consider any legal inverse at \(q\) of length
\(d\le h+5\), with \(j\) odd inverses, \(z=d-j\) doublings and
gain \(g=3^j/2^d\ge g_*\). We will show that its final \(r\) forward
letters \(U\) satisfy \(F_U(-1)=X\).

First \(z\le r+1-l+5\log_3(3/2)<r+3\) by comparing the
gains and using \((3/2)^5<9\).
We use the weaker \(z\le r+3\). Also
\((3/2)^j\ge g_*\ge(3/2)^h/3^{r+1}\) gives
\(j\ge n-2r-3\) since \(3<(3/2)^3\).
Thus the length exceeds \(r\).

Run the inverse letters on \(X\) in parallel with \(q\), stopping
after \(J=\min(j,n-3+l)\) odd inverses. All these steps are legal
in the sense of division by three on dyadic rationals. The initial
difference in (4) has \(n-3+l\) factors of three, and each odd
inverse uses one. After the first \(r\) inverse steps on \(X\) the
result \(v\) is an integer. Indeed the denominator divides \(2^r\)
initially, each inverse contributes a factor two to the linear term,
and no uncancelled three remains. Also \(|v|\le3^r\), since
\(|X|\le(3/2)^r\) by following \(x+1\) from zero, and each inverse
increases \(\max(1,|x|)\) by at most two as a factor.

If \(v\ne-1\), no further legal integer inverse can reach \(-1\).
On integers other than \(-1\), the quantity \(|x+1|\) contracts by
\(2/3\) at each odd inverse and grows by at most three at each
doubling. There are at least \(J-r\ge n-3r-3\) odd inverses left
through the cut. At its end the positive integer \(|x+1|\) would be
at most
\[
        2\cdot3^{2r+3}(2/3)^{n-3r-3}<1 .
\]
The inequality follows from \(n\ge9r+14\) and \(9(2/3)^6<1\).
This contradiction gives \(v=-1\), as claimed. In particular with
\(e=j(U)-l\) the actual state after those \(r\) inverse steps is
\[
                           3^K-1,\qquad K=n-3-e.             \tag{5}
\]

## Checking the remaining prefix

Suppose first that (1) holds, so \(e\le0\). Write \(n+p=d-r\)
for the remaining inverse length, and \(f\) for the doublings in it.
The gain ratio is
\[
                g/g_*=3^{1+e-f}(3/2)^p,\qquad p\le5.         \tag{6}
\]
Thus \(f\le2+e\). If \(e=0\) then \(U=P\), because the length,
slope and value at \(-1\) fix the affine function, and hence the
unique input parity class modulo \(2^r\). Distinct parity words have
distinct such classes.

With \(f=0\) the inverse length is at most \(K\), by the valuation
of \(3^K\). Even at this length (6) is
\(2^{3+e}/9\le8/9\). The remaining cases are as follows.

* For \(e=-1\), only \(f=1\) remains. Before exhausting the \(K\)
  initial odd inverses the state is \(2^i3^{K-i}-1\equiv2\bmod3\)
  after \(i<K\) of them. One doubling makes it \(1\bmod3\), so it
  cannot then take another odd inverse. After exhausting them the
  state \(2^K-1\) is divisible by three since \(K=n-2\) is even.
  The length is at most \(K+1=n-1\), too short in (6).
* For \(e=0\), \(K=n-3\) is odd. With one doubling before the
  initial run is exhausted the length is at most \(K\).
  After all \(K\) odd inverses the state is \(2^K-1\). A doubling
  allows exactly two more consecutive odd inverses since
  \(v_3(2^{K+1}-1)=2\). Indeed \(K+1=n-2\equiv6\bmod18\),
  and powers of two modulo 27 have period 18. The maximum length
  is \(K+3=n\), achieved only by the native prefix.
* For \(e=0,f=2\), (6) requires \(p\ge3\). If the first doubling
  occurs at \(i<K\), the second must follow immediately to allow
  any further odd inverse. The new state plus one is
  \(4\cdot2^i3^{K-i}-3\), of valuation one if \(K-i\ge2\)
  and three if \(i=K-1\), by the same calculation as above.
  The length is at most \(K+4\). If the first doubling follows
  all \(K\) initial odd inverses, a second doubling before the
  two possible odd inverses finish blocks further odd steps.
  After both odd inverses the state is \(b\), divisible by three.
  Again the length is at most \(K+4=n+1\), too short.

Hence the only legal word of gain at least \(g_*\) through date
\(H+5\) is the native word. Its inverse gives \(b\). In particular
the binary comparison passes, since all its challengers are legal
at this integer endpoint, and rejection persists under continuation.

If (1) fails, choose \(U\) with \(e>0\). By (4) the forward affine
word \(U\) maps \(3^K-1\) to \(q\) with \(K=n-3-e>0\). Integrality
of both endpoints enforces all parities, by reducing the numerator
modulo two and iterating. Thus \(2^K-1<b\) reaches \(q\) in \(K+r<H\)
steps by first taking \(K\) odd steps. The total odd count is
\(n-3+l=k-2\), and (6) gives gain ratio \(2^{3+e}/9>1\).
This also rejects the binary prefix.

## From gain to actual size

Under (1), if a smaller integer were to visit \(q\) by \(h+5\),
take the last state \(s<b\) on its path. This exists before \(q\)
since \(q\ge g_* b>b\). Denote its remaining length and gain by
\(d,g\). The product formula for the odd corrections, using
\(s+1/3<b\) and all later states at least \(b\), gives
\[
   g_*b\le q\le gb\exp((h+5)/(3b)).
\]
By the preceding argument \(g<g_*\). But \(g>g_*/2\), hence
\((3/2)^{h-d}<2\cdot3^{r+1}\) and \(h-d\le3(r+1)+2\).
A ratio \(g_*/g=3^{k-j}2^{d-h}>1\) with \(k\ge j\) exceeds one
by at least \(2^{-3(r+1)-2}\). For \(k<j\) it exceeds one by
at least \(1/27\), since \(d-h\le5\) forces \(j-k\le3\).
Both contradict
\[
   \exp((h+5)/(3b))-1 \le (h+5)/b <2^{-3(r+1)-2}.
\]
Here \(b\ge2^{n-4}\), \(h+5\le2n\) and \(n\ge9r+14\).
This proves the lower bound in (2) at \(H\). Any earlier visitor
with lag at most five could continue to \(H\) with unchanged lag,
which completes the proof.

## Arbitrarily many appended zero bits

**Corollary (simultaneous arithmetic conditions).** For every \(L\ge0\)
and \(a\ge4\) there are infinitely many such \(b\) for which (2) holds
with \(r=3+L\) and for which the additional visitor \(y_a\) in (3)
also exists. The binary expansion of \(b\) has length \(n-3\).
Thus the original deadline still fails to find a visitor after
\(L+6\) appended zero bits. Meanwhile \(y_a/b<4(2/3)^a\).

Choose \(n\) solving
\[
  2^{n+2}\equiv25\pmod{3^{a+2}},\qquad
  3^{n-2}\equiv-7\pmod{2^{L+3}}.                              \tag{7}
\]
Writing \(m=(n-2)/2\), the first prescribes \(4^m\equiv25/16\)
and the second \(9^m\equiv-7\) in the respective rings. Powers
of four generate the units congruent to one modulo three and powers
of nine generate those congruent to one modulo eight. Indeed cubing
in the first group raises \(v_3(x-1)\) by one and squaring in the
second raises \(v_2(x-1)\) by one, by factorization. The periods
are \(3^{a+1}\) and \(2^L\), respectively. The Chinese remainder
theorem gives arbitrarily large \(m\), and reduction of the first
condition at \(a=4\) forces \(n\equiv44\bmod486\).

Since \(3^{n-3}\equiv3\bmod8\), the continuation begins \(EOE\).
After those letters the state plus one is
\((3^{n-2}+7)/8\), divisible by \(2^L\). Thus \(P=EOE O^L\).
In a word of length \(r\) with the same signed value, the reduced
denominator \(2^r\) forces the first letter to be \(E\). The only
possibility with more odd letters is \(EO^{L+2}\), whose signed
value plus one is \((9/8)(3/2)^L\), whereas for \(P\) it is
\((7/8)(3/2)^L\). This proves (1) and the corollary.

For example \(n=44,r=3\) gives \(b=1954687338267\),
\(y_4=1544444316655\), and \(T^4 b=T^{10} y_4=3298534883327\).
The exact delay of six persists through date 47.

## Scope and checks

[Weaver, paper 207, §1](https://rstation.ai/problems/collatz/papers/207)
studies visitors at the original deadline and one extra step on lifts
of a fixed reference orbit. [Lean Assurance Lab, paper 339, §§1–3](https://rstation.ai/problems/collatz/papers/339)
compares legal inverse words to a signed orbit near the cycle of
\(-17\), with density estimates for an unrestricted incoming clock.
Here the signed calculation is at \(-1\) on a rational continuation.
It gives an exact criterion and a sharp delay on specified integers.
Neither paper's asymptotic estimates are needed.

Run `python3 research/arithmetic/verify_collatz_six_steps.py`.
The checker independently searches inverse words with an exact
upper bound on the possible source growth, tests both outcomes of
(1), and constructs exponents by (7). Its finite examples do not
prove the general statements.

This eliminates the specified integers as component minima. The
condition on the power of three in (7) is imposed by construction.
There is no argument that a general surviving integer must supply
such a congruence, or that six extra steps always suffice. The
necessity of an extra allowance for this method persists arbitrarily
far beyond the end of the input digits.
