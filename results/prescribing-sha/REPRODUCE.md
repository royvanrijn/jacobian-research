# Rebuilding the paper and checking the examples

Extract the source archive into one directory and run the commands below there. No repository checkout, downloaded tables or network calls are needed. Do not disable assertions.

## Paper

The recorded build used TeX Live 2023/Debian, pdfTeX 1.40.25 and latexmk 4.83.

~~~sh
SOURCE_DATE_EPOCH=1798588800 FORCE_SOURCE_DATE=1 latexmk -pdf -jobname=paper -interaction=nonstopmode -halt-on-error main.tex
~~~

The source includes the bibliography. Byte agreement depends on the toolchain and fonts. The intended output has 33 pages.

## Algebraic checks

The reference run used Ubuntu 24.04, Python 3, PARI/GP 2.15.4, SageMath 10.9 and g++ 13.3.0 with C++17. The commands in this section need only GP and ordinary Python. The full row calculations use up to eight workers. In a Sage environment the Python executable importing sage.all can replace sage -python.

~~~sh
gp -q -f -s 256M descent.gp
python3 algebraic.py
python3 spin.py
~~~

The GP file checks the discriminants, three principal ideals of norm two, unit norm and dyadic residue data in §2. It also checks the rows and nonzero first pairings at 367 for all three third primes in §6, and the vanishing first pairing at 487 for 181. For ellrank output [r,R,s,L] the values used are R+s and s. The former gives the two-Selmer dimension here. The latter is the rank of the first pairing. No inference uses the success of the optional search for points.

The Python driver uses the GP file on disjoint consecutive intervals of 5,000. It enumerates the primes up to 200,000 congruent to 3 modulo 4 and nonsquare modulo 431. Tests for the pair twists of 13, 137 and 181 short-circuit as soon as the dimensions disagree with 2, 2 and 0. For the 567 matches it checks dimension two on the full twist. Exactly 279 first forms are nonzero. The sorted ASCII lines containing prime, one space, first pairing bit and LF have SHA-256

~~~text
121780e8805e4b4b557fbbad651bb1dcac2a72ba315597e98e5b72499b98a65d
~~~

The finite permutation calculation checks 192 elements, 96 embeddings, eight markings over a prime, two normalized markings, 1,728 directed pairs with forward label one and reverse label zero, and 1,024 transported four-torsion inertia tests. This is a finite model check. It does not construct ray class fields or numerically evaluate the second pairing by the residue formula.

## The affine parity example in §3.3

~~~sh
python3 bridge.py
~~~

This command requires Python 3.10 or later and PARI/GP. For each h in 2, 3, 4 the script takes every nonzero column, chooses an annihilator basis and checks that one row can change its bit by z(p). For every row on the independent vertices meeting x or p it finds the planes by enumeration. It tries every alternating form on the common kernel, with a repeated column and a prescribed shift, and checks the support and multiplicities of the words. The numbers of row and form pairs are 96, 1,536 and 49,152. This is a finite linear algebra test of the construction.

The script then runs bridge.gp. Of the 38 pair tests, six check independence of X, sixteen check the auxiliary rows on X and sixteen check the rows of the four moving primes on X. There is no condition on the adjacency of the moving and auxiliary primes. For every full twist the script requires R+s = 2 and reads s/2 in the order 421, 557, 509, 577.

| Moving prime | First pairing word |
|---:|:---:|
| 79 | 0001 |
| 487 | 0110 |
| 3659 | 1011 |
| 7 | 1100 |

The first sample fixes the two parity constants by (3.4). Uniformity follows from the variation argument, independently of the sample counts.

## Independent calculation of the same labels by theta counts

~~~sh
sage -python spin.py --anchor
sage -python examples.py
sage -python row.py
~~~

The first command repeats the permutation check and uses integer roots in verify.py for the example at 487. It returns old pair coefficients 0, 0, 4, new pair coefficients 0, 12, −6 and full coefficient −208. The other scripts compile prime_spin_theta.cpp in temporary directories. The square root seed in C++ is corrected by integer inequalities. The input bound is 10^12 and the coefficient algorithm is described in §9. The eigenline, ideal representatives and lattice data are reconstructed locally.

The examples script checks 96 pair and 45 four-prime counts, including the nine simultaneous assignments in §9.3 and all eight triples of first bits on the additional three-plane example. The full row script also checks 64 cases of the two-entry test modulo the known radical. It counts 13,503 pair coefficients, including the three old pairs. It finds 567 row primes, matches the algebraic digest above and checks every cutoff in §9.2. The distribution by valuation minus two, with zeros separate, is 279, 160, 67, 29, 14, 2 and 16. The sorted ASCII lines containing prime, signed coefficient and valuation minus two (inf for a zero), separated by single spaces and terminated by LF, have SHA-256

~~~text
4efc1df4cc7bd55c5f4e02f962f951c3a164e32998398c6b90f816d4feb0ca5e
~~~

The two methods use different mathematical inputs for the first pairing. Both were run in the same research environment. The higher columns are coefficient counts. Their arithmetic interpretation uses the additional comparison (9.2). Neither that comparison nor any infinite prime distribution follows from these calculations.
