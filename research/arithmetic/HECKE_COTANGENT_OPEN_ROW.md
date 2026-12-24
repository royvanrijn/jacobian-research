# The open cotangent row: h = 1, 4 | n, b = 000

The case table at the top of Volume I, Section "Which cotangent directions
survive?"
([cotangent.tex](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-i/03-products/cotangent.tex))
leaves one row open for a prime discriminant \(-p\). There the 2-class group of
the cubic field \(K\) is cyclic (\(h=1\)), the class number \(n\) is divisible
by 4, and the unramified class character \(\chi_a\) has dyadic column
\(b=\gamma(a)=000\). The two outcomes \(e(A)=3\) and \(e(A)=4\) remain
possible, and Conjecture I.1.1 predicts \(e(A)=4\). This note records why the
existing proofs stop there and what the retained data can and cannot test. It
proves no case of the row.

**Proposition (The quartic obstruction is empty in the open row).**
Let \(K\) be a cubic field whose 2-class group is cyclic of order
\(2^m\ge4\), and let \(\chi_a\) be the character of its unramified quadratic
extension. Then there is a character \(\psi\) of the ordinary class group of
order 4 with \(\psi^2=\chi_a\). It is unramified at every finite place and
trivial at the real place. So the argument of the theorem "Four generators at
class number twice an odd number" (`th:twice-odd`) gives no contradiction in
this row.

**Proof.** The 2-part of \(\operatorname{Cl}(K)\) is \(\mathbb Z/2^m\), so its
character group is cyclic of order \(2^m\). Its unique element of order 2 is
\(\chi_a\), and it is the square of either element of order 4. A character of
the ordinary class group is, by class field theory, a character of
\(G_K\) unramified at every finite place and trivial on every real
decomposition group. That proof derives \(V^3=0\) from the impossibility of
such a quartic lift of \(\chi_a\). For \(n\equiv2\bmod4\) the lift cannot exist,
and for \(4\mid n\) it does. ∎

So a proof in the open row must use more than the existence of the quartic
lift. One candidate, not carried out here, is the column \(b'\) of the dyadic
primes against \(\psi\), that is, their classes in
\(2\operatorname{Cl}/4\operatorname{Cl}\). The hope is that \(b'\) would
repeat the transverse, aligned and zero trichotomy of \(b\) one level deeper.
Without the further steps of the cubic equation (BS) this is only a suggestion.
The theorem "Ordinary lines and homomorphisms modulo four" (`th:modfour`)
uses the same kind of deeper dyadic bit in the aligned row.

**Theorem (No database example of the open row).**
Consider the 109 prime levels \(p\equiv7\bmod8\) of characteristic-2 dihedral
records in [records.json](hecke-slice-profiles/data/records.json). Their cubic
fields of discriminant \(-p\) have certified class groups, and 30 of them have
three dyadic primes and \(h=1\). None has \(4\mid n\) and \(b=000\).

The eight fields with \(h=1\) and \(4\mid n\) are listed below.

| \(p\) | \(n\) | \(b\) |
|---|---|---|
| 1879 | 4 | 101 |
| 3407 | 4 | 101 |
| 18047 | 4 | 011 |
| 19919 | 12 | 011 |
| 27647 | 8 | 110 |
| 28279 | 12 | 101 |
| 32327 | 4 | 110 |
| 39631 | 4 | 101 |

**Proof.** This is a finite exact computation by
[check_open_cotangent_row.py](hecke-slice-profiles/replay/check_open_cotangent_row.py)
with PARI/GP 2.15.4. For each level the script runs `nflist`, `bnfinit` and
`bnfcertify`. The column \(b\) is the class of each dyadic prime in
\(\operatorname{Cl}/2\operatorname{Cl}\). ∎

So the stored Hecke tables cannot test the row. The fields with \(b=101\) and
\(b=110\) fall under the transverse theorem. Those with \(b=011\) fall under the
aligned theorem when \(\lambda=1\). When \(\lambda=0\) they fall under the
criterion of `th:modfour`, which does not by itself decide \(e(A)\). A field in the row would have to come from a
census of cubic fields beyond the database, followed by a new Hecke
computation at its level. Neither has been done.

## The deeper column and a census

In the open row each dyadic class lies in \(2\operatorname{Cl}(K)\). Write
\(\mathbb Z/2^m\), \(m\ge2\), for the 2-part, and \(2y_k\) for the coordinate of
the \(k\)-th dyadic prime. The residue \(b'_k=y_k\bmod2\) is well defined
because \(y_k\) is determined modulo \(2^{m-1}\). The bit \(b'_k\) is 1 exactly
when the class is not in \(4\operatorname{Cl}(K)\). Equivalently, \(b'_k=1\)
exactly when \(\mathfrak p_k\), which splits in the unramified quadratic
extension, has residue degree 2 in the unramified cyclic quartic extension
cut out by \(\psi\), because its Frobenius there is \(2y_k\bmod4\).

**Proposition (The deeper dyadic column has even weight).**
In the open row the column \(b'=(b'_1,b'_2,b'_3)\) has even weight. So it is
000, or one of 011, 101 and 110.

**Proof.** Since 2 splits completely,
\(\mathfrak p_1\mathfrak p_2\mathfrak p_3=(2)\) is principal. Hence
\(2(y_1+y_2+y_3)\equiv0\bmod2^m\), so \(y_1+y_2+y_3\equiv0\bmod2^{m-1}\). As
\(m\ge2\), the sum is even. ∎

This is the same parity constraint that gives \(b\) even weight one level up.
The rows 011, 101 and 110 of \(b'\) look like the transverse columns of the
level above. Whether the transverse argument can be run with \(\psi\) in place
of \(\chi_a\) is the natural next question. It has not been attempted.

**Theorem (Census of the open row below 200000).**
Under GRH for the class groups of the fields not listed here, the cubic fields
of discriminant \(-p\) with the following properties are exactly two:
\(p\equiv7\bmod8\) prime, \(p<200000\), 2 split completely, cyclic 2-class
group of order at least 4, and \(b=000\). Both have certified class group
\(\mathbb Z/4\).

| \(p\) | field | \(n\) | dyadic coordinates in \(\mathbb Z/4\) | \(b'\) |
|---|---|---|---|---|
| 51343 | \(x^3+49x-114\) | 4 | 0, 2, 2 | 011 |
| 72871 | \(x^3-47x-242\) | 4 | 2, 2, 0 | 110 |

Of the 528 fields in the range with 2 split completely, 153 have cyclic
2-class group.

**Proof.** The census is
[census_open_cotangent_row.gp](hecke-slice-profiles/replay/census_open_cotangent_row.gp),
run with PARI/GP 2.15.4 at low priority in under 50 minutes. Its output is
[open_cotangent_row_census_200000.txt](hecke-slice-profiles/data/open_cotangent_row_census_200000.txt).
The census classifies fields with `bnfinit`, which is GRH-conditional. The two
fields found were certified by `bnfcertify` in a separate run with the same
calls; the script's final loop repeats that step but was added afterwards and
has not been rerun. ∎

So the row is rare: two fields among 153 below 200000. Both have \(b'\ne000\).
Deciding \(e(A)\) at either level needs a Hecke computation at level 51343 or
72871. Neither has been done.

## A proposed second-order setup

The transverse and aligned proofs read the cotangent coordinates in the
lower-left entries of \(H=\rho(\tau)-I\) and \(J=\rho(F)-\alpha I\) at the three
dyadic places. To first order these entries are linear in the coordinates,
with the bits \(\varepsilon_v(z)\) (at \(\tau\), reciprocity of \(-1\)) and
\(\gamma_v(z)\) (at \(F\), reciprocity of 2) of the Selmer element \(z\) dual to
each coordinate. When \(b=000\), the coordinate \(V\) dual to \(a\) is missing
from every first-order entry. Here we propose to read \(V\) at second order
through the quartic lift.

Write \(\Phi(z)=(\varepsilon(z),\gamma(z))\in\mathbb F_2^3\oplus\mathbb F_2^3\)
for the dyadic reading of \(z\in\operatorname{Sel}_2(K)\). Here
\(\operatorname{Sel}_2(K)\) is spanned by \(-1\), \(a\) and \(\eta\), with
\(\Phi(-1)=(111,000)\) and \(\Phi(a)=0\).

**Proposition (Dyadic reading of the quartic lift).**
In the open row, \(\chi_a\) is trivial on the decomposition groups at the
three dyadic places, and \(\Phi(a)=0\). Let \(\psi\) be an unramified quartic
class character with \(\psi^2=\chi_a\), written additively with values in
\(\mathbb Z/4\). At each dyadic place \(v\), \(\psi\) is unramified with
\(\psi(\operatorname{Art}_v(-1))=0\) and
\(\psi(\operatorname{Art}_v(2))=2b'_v\). Both choices of \(\psi\) give the same
values. Hence the dyadic reading of \(\psi/2\), the vector
\(\Psi=(000,b')\), is well defined. Every cochain \(w\) with \(2w\) equal to
the difference of \(\psi\) and a global \(\mathbb Z/4\)-lift of \(\chi_a\)
unramified outside the Selmer conditions changes \(\Psi\) by an element of
\(\Phi(\operatorname{Sel}_2(K))\). The class of \(\Psi\) in
\((\mathbb F_2^3\oplus\mathbb F_2^3)/\Phi(\operatorname{Sel}_2(K))\) is
therefore an invariant of the field. If the second-order reading proposed
below holds, this class must vanish for a change of coordinates to remove
\(V\) from the dyadic entries at second order.

**Proof.** The character \(\chi_a\) is unramified everywhere, and the dyadic
primes split in \(K(\sqrt a)\) because \(b=000\). So \(\chi_a\) vanishes on
\(G_{K_v}\cong G_{\mathbb Q_2}\), and \(\Phi(a)=0\). The character \(\psi\) is
unramified at \(v\), so it vanishes on the unit \(-1\). Its value on the
uniformiser 2 is the Artin symbol of \(\mathfrak p_v\) in the cyclic quotient
\(\mathbb Z/4\) of \(\operatorname{Cl}(K)\), which is \(2y_v\bmod4=2b'_v\).
The other lift is \(\psi+2\chi_a\), with the same local values. Two
\(\mathbb Z/4\)-valued lifts of \(\chi_a\) differ by twice a quadratic
character. If both satisfy the Selmer conditions, that character is a Kummer
character of an element of \(\operatorname{Sel}_2(K)\), whose dyadic values on
\(-1\) and 2 are \(\Phi(z)\). ∎

With the places ordered so that \(\varepsilon(\eta)=100\), the two known fields
read as follows. The values come from
[second_order_columns.gp](hecke-slice-profiles/replay/second_order_columns.gp),
with output in
[second_order_columns.txt](hecke-slice-profiles/data/second_order_columns.txt).

| \(p\) | \(\eta\) | \(\gamma(\eta)\) | \(\lambda\) | \(b'\) | class of \(\Psi\) |
|---|---|---|---|---|---|
| 51343 | \(-u\) | 110 | 1 | 101 | nonzero |
| 72871 | \(u\) | 101 | 1 | 110 | nonzero |

Here \(u\) is PARI's fundamental unit. The image \(\Phi(\operatorname{Sel}_2)\)
is spanned by \((111,000)\) and \((100,\gamma(\eta))\), and \((000,b')\) is not
in it in either case. In both cases \(b'+\gamma(\eta)=011\).

**What remains.** The proposal is that, after the first-order normalisation
of the transverse proof, the lower-left entries of \(H\) and \(J\) at \(v\)
carry \(V^2\) with coefficient \(\Psi_v\), modulo the first-order coordinates.
The cubic equation (BS) of the section on inertia is the place to derive this.
There the \(V^3\) coefficient of \(\partial Z'\) is \(\chi_a\smile\chi_a\), and
its primitive is \(\psi\). The derivation has not been carried out, and the
weights are not settled. The quartic primitive is read at \(V^3\) in (BS)
rather than at \(V^2\), so the correct statement may involve \(V^3\) or a
product \(Vx\). If the reading holds, the transverse argument would rerun with
\(V\) of doubled weight in the dyadic entries. The nonvanishing class of
\(\Psi\) would then play the role of the transverse condition, and the plane
curve on \(M\) and the Fricke weight count would have to be redone with the new
weights. None of this is proved here.

## Evidence

- [check_open_cotangent_row.py](hecke-slice-profiles/replay/check_open_cotangent_row.py)
  needs PARI/GP and runs in about a second.
- The proposition is a written argument from class field theory. It has had
  internal review only.
