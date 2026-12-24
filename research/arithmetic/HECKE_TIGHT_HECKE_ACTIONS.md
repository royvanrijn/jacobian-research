# Hecke operators on the tight-ideal quotients

The theorem on families of tight ideals in
[HECKE_SLICE_PROFILES.md](HECKE_SLICE_PROFILES.md), section "Families of tight
ideals", describes the quotient \(V\) of each deficient table as a module over
the algebra of slice operators. It does not say which Hecke operators act. The
decoded tables carry no operator names. The retained named-operator tables do:
their bases contain \(T_\ell-\varepsilon_\ell\) for the listed primes. Such
tables exist at levels 1055, 3639 and 3431 among the deficient levels, in
[data/named](hecke-slice-profiles/data/named). There are none at 21737, 39023,
37087, 36191 or 18097.

For a good odd prime \(\ell\), with \(\ell\nmid N=q_1q_2\) and \(q_1<q_2\), put
\(t(\ell)\) for the residual trace bit, which is 1 exactly when
\(\operatorname{Frob}_\ell\) has order 3 in the dihedral image. Then
\(\operatorname{Frob}_\ell\) is a transposition exactly when
\((-N/\ell)=-1\). Put \(g(\ell)=(\ell/q_1)\), the value at \(\ell\) of a genus
character of \(\mathbb Q(\sqrt{-N})\); when \(t(\ell)=1\) it equals
\((\ell/q_2)\).

**Theorem (Hecke operators on V at levels 1055, 3639 and 3431).**
For the named primes at the three levels the following hold. The statement
concerns those primes only.

1. The named blocks have the dimension, the quotient \(V\) and the number of
   tight ideals of the decoded tables: dimension 24, 28, 24, \(\dim V=6,8,10\)
   and 15, 31, 87 tight ideals.
2. At 1055 and 3639, \(V\) is free of rank 2 over \(\mathbb F_2[h]/(h^k)\) with
   \(k=3,4\), and the radical acts through \(\mathbb F_2[h]/(h^k)\). For the good
   odd primes up to 37 the coefficient of \(h\) in \(T_\ell-\varepsilon_\ell\)
   is 1 exactly when \(t(\ell)=1\) and \(g(\ell)=-1\). This holds for
   \(\ell=3,7,17,23\) at 1055 and \(\ell=5,17,23\) at 3639. Each such operator
   can serve as \(h\). The operators \(U_{q_1},U_{q_2}\) act as zero on \(V\).
3. At 3431 the radical acts on \(V\) through a plane \(\Pi\) of operators with
   \(\Pi\Pi=0\). The plane lies in the socle of the algebra \(\mathcal B\) of
   [HECKE_TIGHT_IDEALS_3431.md](HECKE_TIGHT_IDEALS_3431.md) and avoids
   \(a^3\). For the good odd primes up to 37, \(T_\ell-\varepsilon_\ell\) is a
   fixed vector \(\pi_1\in\Pi\) when \(t(\ell)=1\) and \(g(\ell)=-1\)
   (\(\ell=5,13,29\)), and an independent vector \(\pi_2\) when
   \(\operatorname{Frob}_\ell\) is a transposition (\(\ell=7,17,19,23\)). It
   is zero otherwise (\(\ell=3,11,31,37\)). Also \(U_{47}\) and \(U_{73}\) act
   as \(\pi_1\), and \(T_2-1\) as \(\pi_2\).

**Proof.** These are finite exact checks over \(\mathbb F_2\) on the retained
named tables, made by
[check_named_tight_actions.py](hecke-slice-profiles/check_named_tight_actions.py).
The position of the Hecke plane in \(\mathcal B\) in item 3 is computed on the
decoded table. ∎

So the reading of \(V\) by \(h\) at 1055 and 3639, and by \(\pi_1\) at 3431, is
the same rule: Frobenius of order 3 together with an odd genus character. At
3431 the second Hecke direction reads transpositions. The large slice operator
\(a\) at 3431, with \(a^3\ne0\), is not in the Hecke image.

The proposition on twist gradings puts \(T_\ell\) in odd degree for
\(\chi_{q_1}(\ell)=-1\). That accounts for the role of the genus character but
not for the condition \(t(\ell)=1\). At 1055 the transposition \(\ell=13\) has
\(g(\ell)=-1\) and zero coefficient of \(h\). Whether the rule holds for all
good primes, and how it follows from the twist grading and the dihedral
quotient, is open. A check at further primes needs named operators that the
retained tables do not contain.

## Evidence

- [check_named_tight_actions.py](hecke-slice-profiles/check_named_tight_actions.py)
  uses the Python standard library, the functions of
  [check_slice_profiles.py](hecke-slice-profiles/check_slice_profiles.py) and
  the retained named tables. It runs in under a second.
- The named tables were computed in an earlier session with PARI/GP 2.15.4.
  They were not recomputed here.
