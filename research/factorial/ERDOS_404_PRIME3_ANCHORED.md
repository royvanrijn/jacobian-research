# Prime-three binary carries

**Proposition (A distinct-factorial witness through the first depth-fourteen boundary at 3).**
At \(p=3\) one has \(f(1,3)\ge 2{,}391{,}484\).
The [binary witness](erdos404_prime3_anchored_4782969.bin.xz)
uses positive indices strictly below \(N=3^{14}=4{,}782{,}969\).
It includes \(1!\) and selects \(1{,}850{,}086\) indices.
The attained divisibility exponent is
\(J_3(N)=(3^{14}-1)/2=2{,}391{,}484\), in the sense that
the sum vanishes modulo this power of three.

Byte \(k\) records the three bits for indices
\(3k,3k+1,3k+2\). The raw input has \(1{,}594{,}323\) bytes
and SHA-256
\[
 \texttt{85c2575a5a72e000cc253f67f6fa37e9475895b96ab64e5b8bd52c4c3d864d61}.
\]
The search used exact residue masks on a short suffix and
branching over the preceding compatible three-site layers,
with rollback at a failed boundary. The successful search
used at most 102 rollback sites. The verifier depends only
on the stored witness.

For a block \([a,b)\), store the exact integer sum divided by
\(a!\) and the multiplier \(b!/a!\). Concatenating two
blocks adds the latter block's sum times the former
block's multiplier. The [GMP verifier](verify_erdos404_prime3_anchored.cpp)
uses this identity in a product tree, checks the anchored
bits and computes the remainder modulo \(3^{J_3(N)}\).

~~~sh
g++ -std=c++20 -O3 -Wall -Wextra \
  research/factorial/verify_erdos404_prime3_anchored.cpp \
  -o /tmp/erdos404-prime3 -lgmpxx -lgmp
xz -dc research/factorial/erdos404_prime3_anchored_4782969.bin.xz \
  | /tmp/erdos404-prime3 - 4782969
~~~

**Proposition (Short prime-three covers with a preceding pair).**
Let \(p=3\). A window \([Y,N)\) preceded by the two
reserved sites \(Y-2,Y-1\), with \(Y\ge3\), can use
either both reserved sites or neither. For every
\(9\)-divisible \(N>9\), width \(9\) with this option
covers modulo \(3^4\) in units of \(Y!\). For every
\(27\)-divisible \(N>0\), one of widths \(18,27\)
has a positive cut \(Y\) and covers at depth three
with this option, modulo \(3^{J(W-1)+3}\).

The two reserved factorials sum to \(Y(Y-2)!=Y!/(Y-1)\).
Since \(3\mid Y\), both or neither is an independent
normalized shift of \((Y-1)^{-1}\). At depth two,
the ordinary nine-site support already covers except
when \(N/9\equiv1\bmod9\). The two holes there are
\(68,77\bmod81\). The reserved shift is \(-1\)
in that case, and the two complemented supports
together cover.

At depth three, width 18 uses precision \(3^9\).
The weights and reserved shift depend on \(u=N/27\)
modulo \(729\). The width-18 test passes at 707
classes. Width 27 uses precision \(3^{13}\) and
passes at all \(1{,}782\) classes of \(u\bmod3^{10}\)
in the remaining 22 classes modulo \(729\).
The first boundary \(N=27\) uses width 18.
In an anchored induction the preceding pair must
be kept unused while settling digits through \(J(Y)\).

**Proposition (Terminal-pair reservation can fail at prime three).**
At \(N=90\) and \(N=189\), of exact depths two
and three, respectively, every window of length
\(3\le W\le3^{v_3(N)}\) gives incomplete coverage
when the two final sites are removed. Even with
the preceding pair available, the hole counts in
the \(3\)-aligned widths are respectively
\[
       (5,2,6),\qquad (23,51,67,891,440,62,23535,8,2).
\]
The two-sided reservation rule therefore fails in these
width ranges.

For both local propositions the exact checker iterates
the cyclic bitmap update \(S\leftarrow S\cup(S+w)\)
for each allowed factorial weight and for the preceding
shift where present. The positive and negative replays
use only integer arithmetic.

~~~sh
python3 research/factorial/verify_erdos404_prime3_reserved_pairs.py
python3 research/factorial/verify_erdos404_prime3_pair_reservation_failure.py
~~~

The finite witness and the conditional small-jump
covers leave the unbounded binary lifting question open.
