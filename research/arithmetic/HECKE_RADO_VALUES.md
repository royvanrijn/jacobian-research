# The Rado graph from central values of one elliptic curve

Fix
\[
 E_0=[1,-1,1,-9,-8],\qquad
 y^2+xy+y=x^3-x^2-9x-8.
\]
Use **all** odd primes in
\[
 \mathcal P=\{p\nmid 2\cdot431:(-431/p)=-1\}
            =\{p\nmid 2\cdot431:(p/431)=-1\}.
\]
The second description follows from quadratic reciprocity. Put
\(p^*=(-1/p)p\), \(D_S=\prod_{p\in S}p^*\) and \(E_S=E_0^{(D_S)}\)
for every finite \(S\subset\mathcal P\), including \(D_\varnothing=1\).
Thus \(D_{pq}=p^*q^*\) is the signed product congruent to \(1\bmod4\).

Write
\[
 B(S)=\frac{L(E_S,1)\,\#E_S(\mathbb Q)_{\rm tors}^2}
 {\Omega_S\prod_\ell c_\ell(E_S)},\qquad
 U(S)=\mathbf1_{\{v_2(B(S))=0\}},\qquad v_2(0)=+\infty .
\]
Use all finite Euler factors, the integral of the absolute minimal
differential over the whole real curve and all finite Tamagawa factors.

**Theorem (The central-value graph, conditional on strong BSD).**
Join distinct \(p,q\) exactly when \(U(\{p,q\})=1\). This graph is
isomorphic to the countable random graph (the Rado graph). For distinct fixed
\(p_1,\ldots,p_m\in\mathcal P\) and any \(\epsilon\in\{0,1\}^m\),
\[
 \lim_{X\to\infty}
 \frac{\#\{q\in\mathcal P\setminus\{p_i\}:q\le X,\
       U(\{p_i,q\})=\epsilon_i\ \text{for all }i\}}
      {\#\{q\in\mathcal P:q\le X\}}
       =2^{-m}.                                                   \tag{1}
\]
The primes counted in the numerator have density \(2^{-m-1}\) among all
primes. The relative answer persists on restricting both counts to any fixed reduced residue
class compatible with \(\mathcal P\), even modulo the previous primes.
Even the primes \(13\bmod1724\) suffice. Indeed \(1724=4\cdot431\)
and \((13/431)=(2/13)=-1\), so on this single progression all
twists are positive products \(pq\). Every finite or countable
simple graph occurs as an induced subgraph.

For these primes the edge test simplifies to
\[
              v_2\big(L(E_{\{p,q\}},1)/\Omega_{\{p,q\}}\big)=2 .
\]
A nonzero nonedge has valuation at least four. The proof below separates
the unconditional Selmer graph from the conditional identification.
Only pair twists need the arithmetic input for (1).

## Why half of all primes work

**Theorem (The Selmer graph on all transpositions).**
There is a symmetric zero-diagonal binary matrix \(A\) on \(\mathcal P\)
such that, simultaneously for every finite \(S\),
\[
              \operatorname{Sel}_2(E_S/\mathbb Q)
                     \simeq \ker_{\mathbb F_2} A[S].               \tag{2}
\]
The graph with edges \(A_{pq}=1\) satisfies (1), including its progression
version, with \(A_{p_iq}\) in place of \(U(\{p_i,q\})\).
Its vertex set has the largest possible prime density for the extension
property with the zero-Selmer pair test on odd good primes.

**Proof.**
The [base descent](HECKE_PRIME_PAIRING.md#the-plane-from-two-rational-points)
gives \(\operatorname{Sel}_2(E_0)=0\), minimal discriminant \(-431\)
and conductor \(431\). The cubic field is
\(K=\mathbb Q(y)\), \(y^3-y-8=0\), of discriminant \(-431\).
Thus \(V=E_0[2]\) has image \(S_3\) and the sign field is
\(\mathbb Q(\sqrt{-431})\). The odd unramified primes of negative
sign are exactly the transpositions. They have density \(3/6\).
All twists have the same \(V\), without rational fixed vectors.

At every place outside \(S\) the Kummer conditions are unchanged by
[Mazur–Rubin, Lemma 2.10](https://arxiv.org/pdf/0904.3709#page=7).
Indeed the twist is unramified at two, where the curve is good.
At 431 the reduction is multiplicative of discriminant valuation one,
and at infinity the discriminant is negative. At the other good
places the twist is unramified. Splitting at two is unnecessary.
This uses the local lemma directly since their Proposition 3.3
imposes the stronger splitting condition there.

At \(p\in S\) the unramified Kummer line \(L_p\) has dimension one,
the dimension of \(V/(\mathrm{Frob}_p-1)V\). By the same paper,
Lemma 2.11, the ramified twist gives a transverse line \(M_p\).
Both Kummer lines are totally singular for **the same quadratic
form** on \(H^1(\mathbb Q_p,V)\), by
[Klagsbrun–Mazur–Rubin, Lemmas 5.2 and 5.4](https://arxiv.org/pdf/1111.2321#page=12).
This is a nondegenerate binary plane. Its two singular generators
pair to one, so their sum is nonsingular. Thus \(M_p\) is unique
and changing the unit part of the twist never changes it.

Switch only at \(p\). The resulting group injects into \(M_p\)
by the base vanishing. Its dimension is odd by
[Klagsbrun–Mazur–Rubin, Theorem 3.9](https://arxiv.org/pdf/1111.2321#page=7),
since the local distance is one. Denote its unique nonzero class by
\(a_p\). It is ramified at \(p\) and unramified at every other odd
good prime. Consequently the \(a_p\) are independent. In the space
relaxed at \(S\), subtracting the \(a_p\) to kill ramification leaves
a base Selmer class, hence zero. These classes are therefore a basis.

In \(L_q\oplus M_q\), using the unique nonzero generators, set
\(\operatorname{loc}_q(a_p)=(A_{qp},\mathbf1_{q=p})\) for \(p,q\in S\).
In particular \(A_{pp}=0\). The sum of the local Tate pairings of
\(a_p,a_q\) is zero by reciprocity. For \(p\ne q\) only the terms at
\(p,q\) can contribute, and these give \(A_{pq}+A_{qp}=0\).
The \(M_q\) conditions now say precisely \(A[S]x=0\) for
\(\sum x_pa_p\), proving (2). This is the
[switching argument](HECKE_PAIRED_PATHS.md#the-local-coordinates)
without paired supports or auxiliary primes.

**Density with prescribed congruences.**
Let \(F=\mathbb Q(V)\). Restriction to \(G_F\) of the \(m\) previous
classes has joint image \(V^m\). Indeed \(H^1(S_3,V)=0\) by restriction
and inflation for the normal subgroup of order three, whose invariants
vanish. A proper joint image would be killed by a nonzero equivariant
map \(V^m\to V\), since a sum of simple modules is semisimple.
Such a map is a binary linear combination of the projections
since the centralizer of \(\mathrm{GL}_2(\mathbb F_2)\) consists of
scalars. This would give a relation on restriction and hence globally,
contradicting independence.
This gives the multiplicities in the evaluation argument of
[Mazur–Rubin, Lemma 3.5](https://arxiv.org/pdf/0904.3709#page=9).

The residual action together with chosen cocycles therefore cuts out
a finite Galois extension \(H\) with group \(V^m\rtimes S_3\).
For a fixed modulus \(h\) one has
\[
                H\cap F(\zeta_h)=F.
\]
Indeed the Galois group of the intersection over \(F\) is a quotient
of \(V^m\) with trivial \(S_3\)-action, since the cyclotomic factor
is abelian. There is no nonzero such quotient. For each compatible
residual transposition \(\sigma\) and cyclotomic action the lifts
therefore run freely over \(V^m\). Projection of the cocycles to
\(V/(\sigma-1)V\) gives each binary vector exactly \(2^m\) times.
The bits are conjugacy invariant since changing a lift by conjugation
transports coinvariants isomorphically and a binary line has only
one nonzero element. At unramified primes these evaluations are the
\(L_q\)-coordinates above. Apply
[Chebotarev in natural density](sources/lenstra-chebotarev-density-notes.pdf#page=3),
Theorem 3.1, to the finite compositum. This includes \(m=0\).
Compatibility for \(q\equiv b\bmod h\), \((b,h)=1\), just means
\((b/431)=-1\) if \(431\mid h\), with no extra condition otherwise,
by the Chinese remainder theorem.

Every finite disjoint pair of vertex sets has infinitely many fresh
witnesses adjacent to all of the first and none of the second.
Enumerate this graph and any other countably infinite graph with the
extension property. Extend a finite induced isomorphism by alternately
taking the first unused vertex on each side and matching its pattern
on the other. The union is an isomorphism. The one-direction construction
embeds any countable graph, even in increasing prime order. See
[Cameron, §§1.1–1.2](https://arxiv.org/pdf/1301.7544) for this
characterization and the classical prime example using quadratic
residues. Here even prescribing the residue of the next prime modulo
every earlier vertex leaves the edge bits fair. The limit fixes the
prefix and modulus. It gives no uniform estimate for growing prefixes
or a common cutoff on all the primes.

**Sharpness.**
For any two odd good primes of opposite sign the same local comparison
has distances one and either zero (three-cycle) or two (identity).
The Selmer dimension is odd by Theorem 3.9. Hence no edge crosses
the two sign classes under the zero-Selmer test. Two vertices of
opposite sign could have no common neighbour. A vertex set with
the extension property must lie in one sign class and so has upper
prime density at most \(1/2\). The same bound holds for the central-value
test under the BSD input on all odd good pairs.

## Passing to central values

Here is the precise conditional step. Use
[strong elliptic BSD, Theorem 1.1 and (1.1)](sources/openai-strong-elliptic-bsd-2026-12-25.pdf#page=1)
as an assumption on the twists in question. It suffices that nonvanishing
be equivalent to rank zero and that at rank zero the two-primary group
be finite with \(v_2(B(S))=\log_2\#\mathrm{Sha}(E_S)[2^\infty]\).
No positive-rank leading coefficient or odd-primary order is needed.
The cited preprint's proof chain is not verified here.

Since \(E_S(\mathbb Q)[2]=0\), Kummer gives
\[
 \dim\operatorname{Sel}_2(E_S)
  =\operatorname{rank}E_S(\mathbb Q)+\dim\mathrm{Sha}(E_S)[2].
\]
Positive rank forces \(B(S)=0\). At rank zero the regulator is one
and a finite two-primary group is trivial exactly when its two-torsion
vanishes. Thus \(U(S)=1\) exactly when the Selmer group is zero.
For a pair the matrix is
\(\left(\begin{smallmatrix}0&A_{pq}\\A_{pq}&0\end{smallmatrix}\right)\).
Its nullity is zero on an edge and two on a nonedge. A nonzero
nonedge therefore has \(v_2(B)\ge2\), while a vanishing value cannot
be a unit. This proves (1).

For the simplified test complete the square to obtain
\(g(x)=x^3-3x^2/4-17x/2-31/4\). The twist
\(Y^2=D^3g(x/D)\) is integral after \(Y=y+(x+1)/2\) since
\(D\equiv1\bmod4\). Its discriminant \(-431D^6\) has every valuation
below twelve, proving minimality. It is good at two and has type
\(I_1\) at 431. At \(p\mid D\) write \(D=pu\). The auxiliary cubic
in [Tate's algorithm, Cremona §3.2, steps 19–37](sources/cremona-modular-elliptic-curves-chapter3.pdf#page=6)
is \(u^3g(X/u)\) modulo \(p\) in the completed-square coordinates.
It has distinct roots over the algebraic closure, exactly one rational.
This gives type \(I_0^*\) and \(c_p=2\). There is no odd torsion,
since it injects at two into a group of order \(2\) or \(4\)
(\(a_2(E_0)=-1\) and the twist is unramified). Thus
\[
              B(S)=2^{-|S|} L(E_S,1)/\Omega_S.                    \tag{3}
\]

On the [original density-\(1/8\) vertices](HECKE_PRIME_DEPTH.md#graphs-from-selmer-ranks)
there is also a short direct proof. The
[whole Selmer space calculation](../../results/hecke-algebras-and-arithmetic-at-2/volume-iv/kernels.tex)
already gives (2) there before any further twist. The two-by-two
test identifies the two induced graphs, and the original graph
theorem gives (1) relative to that smaller denominator, hence absolute
density \(2^{-m-3}\). Its extra singleton tests enforce the split
toric and strict dyadic conditions for level raising. The elliptic
graph only needs the actual twist conditions. For example \(7\)
fails the [split diagonal test](HECKE_PRIME_DEPTH.md#the-cycle-at-431)
but is a vertex here.

## What all the pair values determine

**Corollary (Perfect matchings and joint unit tests).**
Under the same input for finite products, every unit bit is determined
by the pair bits. In \(\mathbb F_2\),
\[
 U(S)=\det A[S]
     =\sum_{\pi\ \mathrm{perfect\ matching\ of}\ S}
                  \ \prod_{\{p,r\}\in\pi} U(\{p,r\}).             \tag{4}
\]
The empty set has bit one and odd sets have bit zero. In fact
\(v_2(B(S))\ge\operatorname{nullity} A[S]\), with infinity allowed.

Indeed (2) and Kummer give the determinant test and bound. In the
determinant expansion inverse permutations cancel in pairs. A surviving
involution has no fixed points by the zero diagonal, and squared
entries equal the entries. This gives (4).

Fix a finite prefix \(P\) and any list \(S_j\subseteq P\).
For a fresh \(q\), expansion at its matched partner gives
\[
 U(S_j\cup\{q\})=\sum_{p\in P} C_{jp}A_{pq},\qquad
 C_{jp}=\begin{cases}
 U(S_j\setminus\{p\}) & p\in S_j,\\
 0 & p\notin S_j .
 \end{cases}
\]
Thus every prescribed list of answers has relative density zero
outside \(\operatorname{im} C\) and \(2^{-\operatorname{rank}C}\)
inside it, also in compatible progressions. This follows by counting
the fibres of a linear map on the uniform column in (1). For example
the four-prime unit test with three old vertices is the sum of the
three new bits weighted by the opposite old edges.

## Exact examples without the general BSD assumption

**Proposition (Two finite central-value graphs).**
The fixed pair \(7,17\) is an edge with \(B=1\). Its four possible
neighbourhoods already occur as follows.

| \(q\) | \(B(\{7,q\})\) | \(B(\{17,q\})\) | edges to \(7,17\) |
|---:|---:|---:|:---:|
| 13 | 0 | 1 | 01 |
| 31 | 16 | 4 | 00 |
| 37 | 1 | 1 | 11 |
| 43 | 1 | 4 | 10 |

On the original four-cycle \(73,79,239,743\) the successive edge
values, closing back to 73, are \(1,25,225,9\). The diagonals
\(73,239\) and \(79,743\) give \(0,100\) respectively. The four-prime
sets \(7,13,17,31\) and \(7,13,17,37\) give \(B=1,4\) respectively.
The first has one perfect matching and the second has two.

**Proof and replay.** For \(D=D_S\) or \(-3\) let \(f\) be the
weight-two newform of \(E_0\) by [Wiles, Theorem 0.4](sources/wiles-modular-elliptic-curves-1995.pdf#page=6).
In the full weight-two modular symbol space at 431 intersect
\(T_2=-1,T_3=3\), then take each sign of complex conjugation
separately. The dimensions computed over \(\mathbb Q\) are
\(73,2,1\) for the full, joint and each signed space, respectively.
The symbol of the integral of \(2\pi i f(z)\,dz\) lies in the joint
space by Hecke equivariance, equivalently by integrating the weight-two
Hecke formula along each path. Its two projections are nonzero.
Otherwise the real or imaginary part of a primitive would have zero
periods (take paths from a cusp to its translates), hence descend to
a harmonic function on the compact curve and be constant.

Choose any nonzero rational generator \(X_\pm\) of each line and set
\[
 R(D)=\sum_{a\bmod |D|}\chi_D(a)
       X_{\operatorname{sgn}D}\{\infty,a/|D|\},
 \qquad \chi_D=(D/\cdot).
\]
Use the trivial character for \(D=1\). Conjugation sends the endpoint
to its negative, so only the indicated projection contributes.
The same sum for the integral symbol equals
\(\tau(\chi_D)L(E_0^{(D)},1)\). Indeed the sum of translates of
\(f\) weighted by \(\chi_D\) has Fourier coefficients
\(\tau(\chi_D)\chi_D(n)a_n\) by the primitive Gauss sum identity.
These are the twist coefficients up to the common factor because
\((D,431)=1\). Integrate down the imaginary axis using the Mellin
integral, which converges at both cusps. The quadratic Gauss sum
is \(\sqrt{|D|}\) for positive \(D\) and \(i\sqrt{|D|}\) for
negative \(D\). By the minimal equation above,
\(\sqrt{|D|}\Omega_{E_0^{(D)}}\) is constant for each sign, by
substituting \(x=|D|t\) in the real period. Thus with \(D_0=1\)
or \(-3\) of the same sign,
\[
 \frac{L(E_0^{(D)},1)}{\Omega_{E_0^{(D)}}}
   =\frac{R(D)}{R(D_0)}
      \frac{L(E_0^{(D_0)},1)}{\Omega_{E_0^{(D_0)}}}.              \tag{5}
\]
Both reference sums are nonzero in exact arithmetic. No period
approximation or assumption about a Manin constant enters the ratios.

Both reference quotients are **one**. Here are details of the
absolute scale. Their conductors are \(431,3879<5000\). At 3 the
twist by \(-3\) has \(I_0^*\) with no rational root of the auxiliary
cubic since \(\#E_0(\mathbb F_3)=1\). All Tamagawa factors and both
torsion orders are one. The two Selmer groups vanish by the base
calculation and Mazur–Rubin, Lemma 2.10(ii) at 3 and (iii)–(v)
elsewhere. Thus [Creutz–Miller, Theorem 1.1](sources/creutz-miller-second-descent-1105.4018v2.pdf#page=2)
at analytic rank zero gives a positive odd integer in each case.

For the positive reference, \(0<g(x)<x^3\) on \(x\ge4\), giving
\(\Omega>1\) by integrating both branches there. For the negative
reference use the minimal model \([1,-1,0,-78,287]\) with completed
cubic \(g_0=x^3-3x^2/4-78x+287\). It has a unique real root,
negative. On \([0,4]\) it is at most \(287\) and on \([4,\infty)\)
it is less than \(x^3\), giving \(\Omega>4/17+1\).

For each reference of conductor \(N\) let \(t=e^{-2\pi/\sqrt N}\).
Nonvanishing gives sign \(+1\), so splitting the Mellin integral at
\(1/\sqrt N\) and applying Fricke gives \(L(1)=2\sum a_nt^n/n\).
With \(l<t<h\), the upper bound used is
\[
  2\sum_{n=1}^k
     \frac{\max(0,a_n)h^n+\min(0,a_n)l^n}{n}
       +\frac{4h^{k+1}}{1-h},
\]
since \(|a_n|\le d(n)\sqrt n\le2n\) by Hasse and the Euler
recurrences. For \((k,l,h)=(30,0,3/4),(100,9/10,91/100)\) the
bounds are below \(3,7/2\) respectively. Indeed the positive
exponent \(2\pi/\sqrt{431}>0.3\) gives the first interval by the
quadratic lower bound for the exponential. The other exponent is
between \(0.1\) and \(0.103\), giving the second interval by the
alternating Taylor bounds of degrees two and three for \(e^{-x}\).
Both quotients are consequently below three. This proves the
calibrations and (5) now computes (3).

For a separate check of (2) use the
[cubic reading](HECKE_PAIRED_PATHS.md#the-local-coordinates).
A generator \(w_p\) of the linear prime above \(p\) of norm \(p\)
gives \(z_p=pw_p(13-6y)^{e_p}\), with \(e_p=0,1\) chosen to make
the second dyadic component \(1\bmod4\) in the order
\(24,13,27\bmod32\) of the three roots. This represents \(a_p\)
by the base descent, since the valuation parity at the quadratic
prime is one, all others are even and the unit is fixed by the
dyadic condition. The nonsquare bit of \(z_p\) at the quadratic
prime over \(q\ne p\) reads \(A_{qp}\).

Run the [checker](hecke-slice-profiles/replay/check_rado_values.py)
from the root with Python 3.12.3 and PARI/GP 2.15.4.

~~~sh
python3 research/arithmetic/hecke-slice-profiles/replay/check_rado_values.py
~~~

It uses [the cubic field and residue routines](hecke-slice-profiles/replay/check_selmer_line.py).
The exact \(R(D)\) ratios and local factors give the asserted values.
The comparisons cover all 15 pairs of the first six
primes, all six pairs of the cycle and the two four-prime products.
In the first set, for example, the unique matching on \(7,13,17,31\)
uses \(7,17\) and \(13,31\). These are finite checks of the conditional
rule. They do not prove that rule for other pairs.

## Comparison and remaining input

[Zhai, Theorem 1.1](https://arxiv.org/pdf/1409.0231#page=2)
uses odd primes inert in the cubic field, hence three-cycles. Here
every vertex has splitting type \((1,2)\).
[Burungale–Tian, Theorem A, v2](https://arxiv.org/pdf/2611.11566v2#page=2)
states nonvanishing at zero two-power Selmer corank. Such a converse
alone does not specify the valuation of a nonzero central value.
The precise missing comparison for the pair graph can also be posed
without any group order. With (5) it is
\[
             v_2\big(R(p^*q^*)/R(D_0)\big)=2
                        \quad\Longleftrightarrow\quad A_{pq}=1 .
\]
This is a pointwise test for all distinct vertices. The conditional
proof above supplies it via BSD. No priority claim or independent
verification of the general leading-term input is made.
