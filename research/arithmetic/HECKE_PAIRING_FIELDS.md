# How large a field does a Selmer pairing need?

On the first opposite-pair curve of the 431 four-cycle, detecting
the first pairing at a varying admissible prime costs degree **192**
over \(\mathbb Q\). After fixing that pairing at zero, detecting
whether multiplication of the twist by \(19417\) **changes** the
second bit costs degree **6144**. Even a predictor with a smaller
Galois field has success probability exactly one half in the second
test. The distribution of the individual second bit is still [open](HECKE_PRIME_PAIRING.md#what-the-difference-law-implies-for-one-moving-prime).

Here a field is finite Galois over \(\mathbb Q\). Its observation is
the conjugacy class of Frobenius at the moving prime. It governs
a function if that observation determines the value on the specified
population outside finitely many exceptions. The first two formulas use relative natural prime densities for
**fixed** fields and lists. The [higher comparison](#what-survives-at-every-height-on-a-fixed-cube)
uses products of primes in size order. The fields need not contain the residual, evaluation or local
square fields. We minimise degree, without asserting a unique smallest
field by inclusion.

## Two degree formulas

Use the [simultaneous first pairing theorem](HECKE_PRIME_DEPTH.md#simultaneous-casselstate-pairings)
for a finite list of elliptic curves over \(\mathbb Q\) with common
marked \(V=E[2]\) of image \(S_3\). All linear algebra is binary.
An admissible prime \(r\) acts by a three-cycle on \(V\), lies outside
\(\Sigma\) and is locally square at \(\Sigma\), containing infinity,
two and all bad primes. Write \(S_i\) for the marked two-Selmer spaces,
\(S=\sum S_i\), and \(L=\sum\bigwedge^2 S_i\subseteq\bigwedge^2 S\).
We identify \(\operatorname{Alt}(S)\) with \((\bigwedge^2 S)^\vee\).

For any function \(f\) of a binary vector \(z\) define
\[
 P_f=\{u:f(z+u)=f(z)\text{ for every }z\},\qquad
 \Lambda=P_f^\perp,\qquad k=\dim\Lambda .
\]
Thus \(f\) factors through \(k\) independent linear tests. We allow
arbitrary functions, including the radical, its dimension, or an
indicator of a particular tuple. A constant costs degree one.
The following formulas concern nonconstant functions.

**Proposition (Minimum degree and conditional law).**

**First forms.** Take \(z\in L^\vee\)
to be the joint change of first forms from the untwisted curves.
For \(\Lambda\subseteq L\) put \(d=\dim\sum_{\lambda\in\Lambda}
\operatorname{im}\lambda\), using contraction
\(\lambda:S^\vee\to S\). The minimum governing degree for \(f(z)\) is
\[
                         6\,2^{2d+k}.                       \tag{1}
\]
Every governing degree is a multiple of this one. On one space of
dimension \(s\ge2\) the radical dimension alone costs as much as the
whole pairing, \(6\,2^{2s+\binom{s}{2}}\). Indeed the zero form is
the unique one of radical dimension \(s\), so there are no nonzero
periods. On the [four-cycle](HECKE_PRIME_DEPTH.md#three-simultaneous-descent-tests)
all three first bits together cost \(6\cdot2^{8+3}=12288\).
The same is true of the single event that all three vanish. One
plane alone costs \(6\cdot 2^5=192\).

**Second differences.** Now use a single
curve and \(S=\operatorname{Sel}_2(E)\). Fix distinct admissible primes
\(p_0,\ldots,p_t\) with equal first forms \(B_1(p_i)\). One may replace
\(p_0\) by 1 if that first form is \(B_1(1)\). On further admissible
primes \(r\), prescribe \(B_1(r)\). Put
\[
 F=\operatorname{rad}(B_1(p_0)+B_1(r)+B_1(1)),\quad m=\dim F,
 \qquad D_i(r)=B_2(p_i r)+B_2(p_0 r),\quad 1\le i\le t .
\]
The two entries have domain \(F\) by first-form additivity. The
vector \(D\) fills \(\operatorname{Alt}(F)^t\) uniformly. If \(m\ge2\)
and \(t\ge1\), its exact minimum governing degree is
\[
                 6\,2^{\,2m(t+1)+t+t\binom m2}.              \tag{2}
\]
More generally take \(z=D\) in the definition of \(\Lambda\). For
\(\beta=(\beta_i)\in\Lambda\subseteq(\bigwedge^2 F)^t\) define
\[
\begin{aligned}
 a&=\operatorname{codim}_{\mathbb F_2^t}
       \{c:\textstyle\sum_i c_i\beta_i=0\text{ for every }\beta\in\Lambda\},\\
 d&=\dim\sum_{\beta\in\Lambda,\,i}\operatorname{im}\beta_i,\qquad
 b=\dim\sum_{\beta\in\Lambda}
       \operatorname{im}\big(F^\vee\xrightarrow{(\beta_i)_i}F^t\big).
\end{aligned}
\]
The minimum for \(f(D)\), again dividing every governing degree, is
\[
                        6\,2^{\,2(d+b)+a+k}.                \tag{3}
\]
For the whole tuple take \(a=t,\ d=m,\ b=tm,\ k=t\binom m2\).
This sharpens the [translation lower bound](HECKE_PRIME_DEPTH.md#the-limits-of-prime-labels).
The cost includes the coordinates needed to produce the central
translations, even when only their action on the answers is observed.

**Conditional law.** Given the Frobenius class in *any* field \(K\)
on either population, the vector \(z\) is uniform on a coset of a
subspace \(J_K\) independent of the observed class. This assertion
is for classes of positive relative density. The degree formulas
for \(\Lambda=J_K^\perp\) divide \([K:\mathbb Q]\) if this space is
nonzero. Conversely, for any prescribed \(\Lambda\) there is a field
of the indicated degree revealing exactly those linear tests. In
particular fields with solvable Galois group of derived length at
most three leave the whole vector uniform.

## Why conditioning does not lower the price

The [complete proof in Volume IV, P14.a](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/P14.tex)
uses [the comparison at step two](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/prescription.tex).
Each \(D_i\) is a first form on fixed lifts in a restriction of scalars.
The trace kernel is the diagonal Selmer group, hence isotropic.
The orthogonal lifts supplied by the adjoint calculation can therefore
be replaced by any fixed lifts. At each prime dividing \(p_0p_i\)
the extra local term in
[Morgan (3.5)–(3.6)](https://arxiv.org/pdf/2309.02374#page=11)
is a binary Legendre character, even when the primes do not split at
one another. It can be incorporated into the cup primitive.

The conditional law comes from normalising a Frobenius by conjugation
to set its evaluation vector to zero. The central shifts invisible over
an observation field give the same coset size on every fibre. When a
tested combination \(\beta\) is known only after prescribing the old
pairing, the corresponding central functional can include an arbitrary
old term \(\alpha\). On the scalar coordinates its commutator matrix is
\[
  \begin{pmatrix}
  \alpha+\sum\beta_i & \beta_1&\cdots&\beta_t\\
  \beta_1&0&\cdots&0\\
  \vdots&\vdots&&\vdots\\
  \beta_t&0&\cdots&0
  \end{pmatrix}.
\]
Whatever the old terms, the lower rows impose \(d\) independent
conditions on the first coordinate and the top rows impose \(b\)
on the others. Equality holds when all old terms vanish. Tensoring
with \(V\) doubles this cost. The shear directions cost \(a\)
bits, the tested central vector \(k\) and the residual group a
factor six. P14.a constructs the matching quotient by splitting
off the common radical with the residual order-three action.
The use of an arbitrary observation, including its intersection with
the joint field, is essential to **absolute** minimality.

## How well can a smaller field predict a whole row?

On a plane \(m=2\), for every \(k>0\) one has
\(d=2,\ b=2k,\ a=k\). Hence for **any** \(k\) independent
combinations of the \(t\) second differences the minimum degree is
\[
                           96\cdot64^k .
\]
Let \(q\) be the largest \(k\in\{1,\ldots,t\}\) with
\(96\cdot64^k\le B\), or zero if none. For degree at most \(B\ge1\)
the best limiting success probability of predicting the entire
tuple from the observed conjugacy class is exactly \(2^{q-t}\).
Indeed the conditional cosets have at least \(2^{t-q}\) points.
A minimum field for \(q\) tests attains the bound, using the
trivial field for \(q=0\).

For example, write \(A=[1,-1,1,-9,-8]^{(-17447)}\).
The [four-cycle calculations](HECKE_PRIME_DEPTH.md#three-simultaneous-descent-tests)
give first bit zero on \(A,A_{19417},A_{2393}\).
Take \(p_0=1,\ p_1=19417,\ p_2=2393\). On admissible primes
with first bit zero, the minimum degree for both differences is
393216. The single test \(B_2(19417r)+B_2(2393r)\) costs 6144.

There is also a restriction on predicting **individual** signs.
For any finite list of distinct bases \(p\) from 1 and the
first-zero primes, use a sign predictor \(h_p\) from a fixed field
of degree below 6144 shared by all predictors. Alternatively use
a separate field of degree at most 78 for each predictor. Average
over the same first-zero primes \(r\), without new splitting tests.
Then
\[
 \limsup_{X\to\infty}\sum_p
  \left(\mathbb E_{r\le X} h_p(r)(-1)^{B_2(pr)}\right)^2\le 1.
\]
Indeed each pair of predictors factors through a field of degree
below 6144, since \(78^2=6084\). The sign product involves one
difference, fair conditional on that observation. The predicted
signs times the actual signs thus have Gram matrix tending to the
identity. Project the constant function onto their span. If one
predictor is eventually correct, all the other correlations tend
to zero. This argument leaves open both the possible exceptional
base and the existence of a governing field for its individual bit.

## What survives at every height on a fixed cube?

At a single prime the distribution of the second bit is still open.
On products it is possible to say exactly which part of a higher
pairing table can be read from fixed Frobenius labels. At height
three on a square, for example, all four entries are jointly fair
on earlier survival. Their sum costs **3,145,728** in Galois degree.
No fixed field gives additional information about the table in the
limit. At height four on that same square even the sum becomes
unpredictable.

**Theorem (Fixed translated cubes).**
Use the [first opposite plane](HECKE_PRIME_PAIRING.md) and its
individual first-zero primes. Fix \(d\) independent products
\(a_i\) of such primes, allowing overlaps. Suppose two binary
Selmer classes of the restriction of scalars from
\(\mathbb Q(\sqrt{a_1},\ldots,\sqrt{a_d})\) trace to a basis of
the original plane. This condition is necessary and sufficient for
*some* common multiplier to make all \(2^d\) vertices lift to
\(2^{d+1}\)-Selmer. It holds in every dimension for suitable choices
of directions and on the [square at 19417 and 2393](HECKE_TWO_MARKS.md#computing-the-mixed-bit-over-a-quadratic-field).

Take a uniform squarefree multiplier \(m\le X\) with \(k\) prime
factors in this population outside the fixed supports and any
further fixed exclusions. Let \(E_t\) mean every plane on
\(m\prod_{i\in I}a_i\) lifts to \(2^t\)-Selmer. Put
\(n_j=\sum_{i=0}^{\min(j,d)}\binom di\).
For fixed \(t\ge2,C>0\) and \(t\le k\le C\log\log X\),
\[
 \Pr(E_t)=2^{-\sum_{j=1}^{t-2}n_j}+o(1).
\]
On \(E_t\) the height \(t\) table is a Boolean polynomial of
degree at most \(s=t-1\). Its \(n_s\) coefficients are jointly
asymptotically uniform. Both statements also hold in probability
for empirical frequencies over all divisors when \(k\to\infty\).

The entire history, even when some vertices have already stopped,
is obtained up to \(o(1)\) in total variation by drawing
\[
 P(x)=c+\sum_{\varnothing\ne I\subseteq[d]} 2^{|I|-1}f_Ix_I
                    \pmod {2^{t-1}}
\]
with independent uniform \(c,f_I\) in this ring. Use integer sums
and read the first failure at \(2+v_2(P(x))\), censored after \(t\).
The same rule applies jointly with fixed Galois observations by
keeping the actual group-ring first form as the parities of the
\(f_I\) and drawing the other digits independently. The constant
is entirely fresh. The fixed directions with full trace cost one
more factor of two in degrees at least two than the
[law with moving directions](HECKE_LIFTING_UNIVERSALITY.md#the-experiment-and-the-law).

Given \(E_t\), retain the top coefficients of degree \(s\) and
the entire list of prime conjugacy classes in any fixed finite
Galois field, excluding ramified primes before sampling. The
remaining coefficients can be replaced by independent fair bits
at total variation cost \(o(1)\). This is an averaged conditional
law. For \(s\le d\) the exact minimum governing degrees, given
survival, are
\[
 6\cdot 2^{4n_s+d+\binom ds}\quad\text{for all top coefficients},
 \qquad 6\cdot2^{4\cdot2^s+s+1}\quad\text{for one}.
\]
Each divides any corresponding governing degree. The survival law
and these results without the constant term hold even at \(k=t-1\).

See [Volume IV, Theorem 7.4 and (T3)](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/growing.tex)
for the proof and the minimum for any statistic of the top
coefficients. Use two split test primes common to every twist
in the finite average. With full binary trace the relaxed matrix
\(L\) is even and \(L/2\bmod 2\) is the first pairing, by
[Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
applied with a global relaxed lift. Duplicate a moving prime within
a single first-pairing increment. The two matrices agree modulo
four, so adjoining the direction given by the prime pair gives
another even matrix. The two projections are its signed sums,
and each difference halves the order of the Fourier character.
The last sign uses genuine binary Selmer classes. The test
primes have disappeared from its ramification bound.
The proof uses the exceptional-field estimate of
[Lemke Oliver and Smith, Definition 1.8 and Theorem 1.9](https://arxiv.org/pdf/2405.08383#page=3)
only after passing to faithful quotients which must ramify at a
duplicated prime. No spin estimate or BSD formula enters.

Once every vertex has lifted to height \(d+1\), subset summation
on all monomials is invertible. Given that event, with no labels
retained and \(k\to\infty\), the stopping heights have independent
geometric limits of masses \(2^{d-h}\) for \(h\ge d+1\). This
follows by first taking a fixed cutoff and then bounding the tails.
For any prescribed \(h_x\ge d+1\), \(k\ge\max h_x\) in the stated
range, the limiting frequency of simultaneous rank zero with
primary groups \((\mathbb Z/2^{h_x})^2\) is
\[
                  2^{1-d2^{d-1}-\sum_x(h_x-d)}.
\]
This is before conditioning on survival. On the square four
eights cost \(1/128\), three eights and a specified sixteen
cost \(1/256\). For \(d=3\) eight sixteens cost \(1/524288\)
and the one visible parity costs degree \(412316860416\).

### Exactly when do the survivors escape the labels?

Fix \(2\le h\le t\), \(k\ge t\) in the theorem. Let \(U\) be
a set of vertices. For **every** earlier lifting history of
positive limiting probability in which those vertices survive to
\(h\), their next bits are asymptotically independent fair bits
even retaining fixed Galois observations if and only if
\[
  \operatorname{rank}_{\mathbb F_2}
    (x_I)_{x\in U,\ |I|\le h-2}=|U| .
\]
This includes the constant column. Under this condition their
subsequent histories through \(t\) run as independent fair coins
stopped at the first one. The error concerns the joint law with
the observations, as in the theorem.

In (T1), reveal the coefficient digits below position \(h-2\)
and the binary first form. All carries are now fixed. The fresh
digits in position \(h-2\) give just the displayed evaluation
space. Surjectivity persists at later stages on every surviving
subset. For necessity use the history \(E_h\) with all earlier
digits zero at every vertex. In this case the earlier polynomial
digits are zero coefficientwise. A fixed field governing the
top coefficients therefore reads each parity in the left kernel.

The first possible failure is at \(2^{h-1}\) vertices. At that
size the only obstruction is the sum over an affine
\((h-1)\)-space. Its minimum governing degree is
\(6\cdot2^{4\cdot2^{h-1}+h}\) even if only these vertices need
to survive. In adapted coordinates the top coefficient of the
face is read directly from the projected first pairing, and
necessity holds already on \(E_h\). See (T5) in the volume for
the proof, including the binary minimum-weight argument of
[Leducq, Theorem 1](https://arxiv.org/pdf/1001.2554#page=2).

For a finite check on the four-dimensional cube, this Python 3
enumeration tests every nonempty possible relation up to the
threshold at heights two through five.

~~~python
V = range(16)
for r, expected in enumerate([120, 140, 30, 1]):
    cols = [sum(1 << x for x in V if x & i == i)
            for i in V if i.bit_count() <= r]
    n = 0
    for u in range(1, 1 << 16):
        if u.bit_count() > 2**(r+1) or any((u & c).bit_count() % 2 for c in cols):
            continue
        a = (u & -u).bit_length() - 1
        D = {x ^ a for x in V if u >> x & 1}
        assert len(D) == 2**(r+1) and all(x ^ y in D for x in D for y in D)
        n += 1
    assert n == expected
~~~

### A finite check of (T1) and (T4)

Through height four there are 136 distinct observed histories
on a square and 4416 in dimension three. The following Python 3
check compares the 32768 even-augmentation elements in the signed
group basis on the square with subset summation, and checks the
geometric masses on both cubes. This tests the finite model alone.
The value 5 records survival beyond height four.

~~~python
from collections import Counter
from itertools import product
from fractions import Fraction

for d in [2,3]:
    vertices = range(2**d)
    heights = [5,2,3,2,4,2,3,2]  # 5 means censored above 4
    def tests(y):
        return tuple(heights[z % 8] for z in y)
    def outcomes(f):
        return tests(sum(f[i] for i in vertices if i & x == i)
                     for x in vertices)
    # Subset evaluation of (T1), with effective coefficient ranges
    counts = Counter(outcomes(f) for f in product(*(
        range(0, 8, 2**max(0, i.bit_count()-1)) for i in vertices)))
    N = counts.total()
    if d == 2:
        # Instead enumerate even-augmentation elements in the group basis
        def signs(a):
            y = [sum((-1)**((i & x).bit_count()) * a[i] for i in vertices)
                 for x in vertices]
            return tests(z//2 for z in y)
        signed = Counter(signs(a) for a in product(range(16), repeat=4)
                         if sum(a) % 2 == 0)
        assert signed == Counter({key:16*n for key,n in counts.items()})
        print('d = 2, checked', signed.total(), 'group elements')
    print('d =',d,'histories', len(counts), 'polynomials',N)
    for t in range(2, 6):
        survival = sum(n for h,n in counts.items() if min(h) >= t)
        cost = sum(sum(i.bit_count() <= j for i in vertices)
                   for j in range(1,t-1))
        assert survival * 2**cost == N
        print(t,'all lift',Fraction(survival,N))
    # Includes the censored tail in the geometric law
    n = 0
    for h in product(range(d+1, 6),repeat=len(vertices)):
        cost = d*2**(d-1)-1 + sum(min(i,4)-d for i in h)
        assert counts[h] * 2**cost == N
        n += 1
    print(n, 'surviving patterns')
    for h in ([(3,)*4,(4,3,3,3)] if d==2 else [(4,)*8]):
        print(h, Fraction(counts[h],N))
~~~

### Checking the lower terms in (T3)

A binary test on the degree \(s\) part can be lifted by adding
any lower-degree terms. The following internal check works
directly in the group basis. It measures the common multiplication
rank and the translation stabiliser for every lift of a chosen
basis of every nonzero test space through dimension three.
It compares their minimum cost with the exterior contraction
formula, and includes two sums of third differences in dimension
four. Run with Python 3.10 or later, assertions enabled.
The numbers of lifts by dimension are 2, 18 and 6178, with
64 further tests in dimension four. The degree for two faces
sharing a direction is 3145728 and that for disjoint direction
sets is 3221225472. The test checks finite algebra only.

~~~python
from itertools import product
from math import comb

def rank(rows):
    piv = {}
    for x in rows:
        while x:
            t = x.bit_length()
            if t not in piv:
                piv[t] = x
                break
            x ^= piv[t]
    return len(piv)

def spaces(n):
    v = {0}
    seen = {frozenset(v)}
    todo = [v]
    while todo:
        v = todo.pop()
        for a in range(1, 1 << n):
            if a in v:
                continue
            w = frozenset(v | {a ^ b for b in v})
            if w not in seen:
                seen.add(w)
                todo.append(w)
                basis = []
                for b in sorted(w):
                    if rank(basis + [b]) > len(basis):
                        basis.append(b)
                yield basis

def check(d, s, given=None):
    G = range(1 << d)
    U = [[a for a in G if a.bit_count() == j] for j in range(s+1)]
    low = sum(U[:-1], [])
    # lambda(g) from g = product(1 + u_i) in the group basis
    dual = [sum(1 << g for g in G if g & i == i) for i in G]
    def lift(x, face):
        y = 0
        for i, t in enumerate(face):
            if (x >> i) & 1:
                y ^= dual[t]
        return y
    def totals(rows):
        # rank of common multiplication pairing and dimension of
        # translations modulo the stabilizer, in the group basis
        trans = [[sum(((row >> (g ^ i)) & 1) << g for g in G)
                  for i in G] for row in rows]
        stab = sum(all(t[i] == t[0] for t in trans) for i in G)
        return rank(sum(trans, [])), d + 1 - stab.bit_length()
    count = 0
    for basis in (spaces(len(U[s])) if given is None else given):
        L = [{a for i, a in enumerate(U[s]) if (x >> i) & 1} for x in basis]
        b = [rank(sum(1 << j for j, a in enumerate(U[i])
                      if not (a & c) and (a | c) in f)
                  for f in L for c in U[s-i]) for i in range(s+1)]
        rows = [lift(x, U[s]) for x in basis]
        # With unadapted variables the radical may cost extra translations.
        lower = [lift(x, low) for x in range(1 << len(low))]
        costs = set()
        for extra in product(lower, repeat=len(rows)):
            r, a = totals([x ^ y for x, y in zip(rows, extra)])
            assert r >= sum(b) and a >= b[1]
            costs.add(6 << (4*r+a+len(rows)))
            count += 1
        assert min(costs) == 6 << (4*sum(b)+b[1]+b[-1])
        if given:
            print(basis, b, min(costs))
    return count

for d in range(1, 4):
    print(d, [check(d, s) for s in range(1, d+1)])
# increasing subset masks for d=4, s=2 are 3, 5, 6, 9, 10, 12
print(check(4, 2, [[1 ^ 2], [1 ^ 32]]))
~~~

## Which vertices have to survive for a parity to be readable?

At height five there are **28 twists** with a single binary
relation against cubics. Require just those twists to survive.
Their 28 next bits are independent fair bits even given the
ordered Frobenius observations in any fixed field. Require *one
more* twist in their six-dimensional cube to survive. Now a field
predicts their sum exactly. Its minimum degree is \(6\cdot2^{119}\).

The distinction is between conditioning on a subset and recording
the past everywhere. In the first experiment an integer carry remains
free. The second experiment fixes it. We give an exact test for
any set of vertices, then show that 28 is the first such example
at height five and determine the sharp threshold at every height.
All arithmetic statements here use the [fixed translated cube
theorem](#what-survives-at-every-height-on-a-fixed-cube), including
full binary trace (T) and \(h\le k\le C\log\log X\) for the next
height \(h\). Dimensions and heights are fixed. Uniform laws are
limiting laws in joint total variation. None asserts a distribution
on single moving primes.

### The integer test

**Theorem (Partial survival and the information in a field).**
Put \(s=h-1\). On a nonempty vertex set \(U\), let \(E_h(U)\)
require lifting to \(2^h\)-Selmer at those vertices alone.
Take the rows in \(U\) of the character table
\[
          H_U=\big((-1)^{x\cdot g}\big)_{x\in U,\ g\in G}.
\]
Write \(2^{a_i}\) for its elementary divisors over \(\mathbb Z_2\).
There are \(|U|\) of them by orthogonality. Then
\[
\begin{aligned}
 \Pr(E_h(U))&=2^{1-\sum_i(s-a_i)_+}+o(1),\\
 \dim\{\text{possible next tables}\}&=\#\{i:a_i\le s\},\\
 \dim\{\text{variation with the binary first form fixed}\}
       &=\#\{i:a_i<s\}.
\end{aligned}
\]
The tables are uniform on the resulting space, or on its appropriate
affine translate with the first form fixed. Exactly \(\#\{i:a_i=s\}\)
independent random bits can be read by fixed fields. All remaining
variation is independent of every such observation given those bits.
In particular the probability of predicting the whole table with
the best fixed field tends to \(2^{-\#\{i:a_i<s\}}\).

**Proof.** Write \(L=\mathbb Z_2[G]\) and take the coefficients
of \(f\) in the group basis. Their reduction is the group-ring
first pairing \(z(m)\) from (T2). In (T1), \(H_U f=2P|_U\).
Thus the event requires \(H_U f\equiv0\bmod 2^s\), and the
next bits are \(2^{-s}H_U f\bmod2\). These identities for the
*stopped* digits hold before averaging. Sampling Haar-uniform
\(f\) in \(L\) gives the model after imposing even augmentation.
Any one of the survival constraints already imposes that condition,
giving the factor two. In Smith coordinates a diagonal entry
\(2^a\) costs \((s-a)_+\) zero digits and contributes a fresh
digit exactly when \(a\le s\). Fixing \(z(m)\) fixes every input
parity and leaves exactly the digits with \(a<s\) fresh. The
first-row field in the proof of (T1) reads all of \(z(m)\), and
no further labels affect these fresh digits in the limit. The event
has positive limiting probability, so conditioning is legitimate.

Equivalently, a binary parity on \(U\) can be read on this event
precisely when it lifts to integer weights \(w\) satisfying
\[
                         H_U^\top w\equiv0\bmod 2^s.                 \tag{1}
\]
Indeed Smith coordinates give exactly this annihilator of the
fresh digits. The reading is
\((2^{-s} H_U^\top w)\cdot z(m)\bmod2\). A parity which is
already identically zero is included. This is a divisibility test
on a signed integral lift of the support. Simply checking the
parity against all binary monomials through degree \(s-1\) can
give a different answer.

### An arbitrary recorded past and the minimum field degree

One can retain any specified earlier outcomes, including failures.
A first failure at \(j\) imposes \(H_x f=2^{j-1}\bmod 2^j\).
Survival to \(j\) imposes \(H_x f=0\bmod2^{j-1}\).
Keep even augmentation, and the survival requirements on the
vertices \(U\) to be read. If consistent the conditions give
\(f_*+I\) with \(I\) a lattice of finite index in \(L\). The
limiting probability is \(2/[L:I]\). On \(I\) use the two maps
\[
  \rho(v)=v\bmod2,\qquad B(v)=2^{-s}H_Uv\bmod2 .
\]
Write \(Z_0=\rho(I)\subset R=\mathbb F_2[G]\),
\(B_1=B(I)\), \(B_0=B(I\cap2L)\). Subtract the outputs of
\(f_*\) throughout. The observable quotient is exactly
\[
                     Z_0\twoheadrightarrow B_1/B_0.
\]
Indeed the model is uniform on the joint image. With any fixed
field \(K\), the first-row coset law in Volume IV gives, after
conditioning, the direction \(J_K\cap Z_0\) for the residual
uncertainty in \(Z_0\). To see this, each allowed first row
passes the history at the same rate, since all fibres differ
by translation. For the actual samples the coset containment
holds pointwise. Uniformity within the cosets is an averaged
assertion, as in (T1).

Here is a finite minimisation for *any* statistic of the next table.
If it varies on a coset of \(B_0\) in \(B_1\), no fixed field
determines it. Otherwise pull it back to \(Z_0\), and take the
annihilator \(\Lambda\subseteq Z_0^\vee\) of its translation periods.
Constants cost degree one. For a nonconstant statistic let \(\phi\)
run through linear extensions of these tests to \(R\), so
\(\phi(\lambda)|_{Z_0}=\lambda\). Put
\[
 D_\phi=\{x\in R:\phi(\lambda)(xy)=0\ \forall y\in R,\lambda\in\Lambda\},
 \qquad G_\phi=\{g:g-1\in D_\phi\}.
\]
The exact minimum degree, dividing every governing degree, is
\[
  6\cdot 2^{\,\dim\Lambda+
     \min_\phi(4\dim(R/D_\phi)+\dim(G/G_\phi))}.                  \tag{2}
\]
Dimensions are binary. Formula (T3) is the homogeneous case.

In fact the field must make \(J_K\cap Z_0\) consist of periods,
by the coset law and positive mass on every allowed row. This is
also sufficient pointwise. Extend the tests by zero on \(J_K\),
then linearly to \(R\). In the group of the first-row field \(M\)
let \(N=\operatorname{Gal}(M/(M\cap K))\). Its residual projection
is trivial, since otherwise \(J_K=R\). Its central intersection
is killed by the extended tests. Commuting its elements in the
evaluation group with arbitrary evaluations forces all four scalar
coordinates into \(D_\phi\), by the ordered cup law and the perfect
binary Weil pairing. Commuting an arbitrary element of \(N\) with
evaluations now forces its translation \(g\) to have
\((g-1)R\subset D_\phi\). Counting in the central, evaluation and
base quotients gives the divisibility in (2), retaining the residual
factor six. Conversely \(D_\phi\) is an ideal. Keep the four
evaluations modulo it, the \(\dim\Lambda\) central tests and the
base \(S_3\times(G/G_\phi)\). This gives a quotient of precisely
the indicated order, since the cup law descends and discarded
translations act trivially. Subtracting the evaluations by conjugation
above a three-cycle still works there by the augmentation filtration.
Summing the resulting central increments and adding the known
initial value recovers the tests on the prescribed coset. This is
the quotient argument of [Volume IV, (T3)](../../unpublished/hecke-algebras-and-arithmetic-at-2/volume-iv/growing.tex)
without a homogeneity assumption.

### When forgetting other vertices makes a parity disappear

Call a set a relation if summation over it kills every binary
monomial of degree at most \(s-1\), including the constant. Such
a sum of next bits is readable on full survival \(E_h\) by (T3).
What changes on \(E_h(U)\)?

**Theorem (Sharp threshold for loss of a parity).**
Put \(D=2^s\). For \(|U|<2D\) the next bits on \(E_h(U)\) are
jointly fair without field observations. If \(U\) is itself a
nonempty relation in this range, only its total parity could
be read. There are exactly two behaviours.

* If \(U\) is an affine \(s\)-flat or the symmetric difference
  of two such flats meeting in dimension \(s-\mu\), \(\mu\ge2\),
  a field reads the sum. Its least degree is
  \(6\cdot2^{4|U|+m+1}\) for \(m\) the affine dimension of \(U\).
* In the remaining case \(U\) has affine dimension \(s+2\).
  In suitable coordinates in that span it is the set
  \(\sum_{i=1}^{\mu} x_{2i-1}x_{2i}=1\), with
  \(3\le\mu\le (s+2)/2\). Even retaining any fixed field, the
  whole table is asymptotically uniform.

Consequently the first possible lost parity has support
\(7D/4\) for \(s\ge4,\ d\ge s+2\). There is no loss below
\(2D\) for \(s<4\) or \(d<s+2\). For the threshold example in
dimension \(s+2\), the minimum number of additional vertices
whose survival restores the sum is \(2^{s-4}\). The minimum sets
are precisely one full fibre of the projection to the first
six coordinates, outside \(U\). The restored sum has minimum
degree \(6\cdot2^{4|U|+s+3}\).

**Proof.** Here and below a readable sum is determined on the
given event, without having to recognise the event itself. The
variation before labels contains all degree \(\le s\) binary
polynomials by adding \(2^s x_I\) to \(2P\), for \(|I|\le s\).
These lie in the character lattice since \(2x_i=1-(-1)^{x_i}\).
With the first row fixed one can still use \(|I|\le s-1\).
The minimum-weight argument in (T5) gives surjectivity in the
first case for \(|U|<2D\). In the second, a relation has size at
least \(D\). A relation strictly inside another of size below
\(2D\) would split it into two disjoint nonempty relations.
This proves the assertion about the only possible sum.

By binary monomial duality the indicator of a relation has degree
at most \(d-s\). Indeed complementary degrees with sum less than
\(d\) are orthogonal and the dimensions add to \(2^d\).
The two shapes are the low-weight theorem of
[Kasami and Tokura](https://doi.org/10.1109/TIT.1970.1054545)
in the form of
[Gopalan, Klivans and Zuckerman, Theorem 9](https://www.cs.utexas.edu/~klivans/rm.pdf#page=6).
The degree must be exactly \(d-s\), since a smaller degree gives
weight at least \(2D\). Orders zero and one give only the flat
under the strict cutoff. In the quadratic shape one pair gives
a flat and two pairs give a symmetric difference. Both nonflat
shapes have size \(2D(1-2^{-\mu})\). We give a short check
through the sharp threshold below.

Translate the origin and use adapted coordinates as necessary.
An affine change only permutes character columns and changes their
signs. In the first case take the indicator of the flat or the
**integer difference** of the flat indicators. Their transforms
are divisible by \(D\) by orthogonality. This proves (1) even
if the intersection did not survive. For the quadratic case
use the six-dimensional slice with all remaining coordinates zero
inside the affine span. Let \(r=x_1x_2+x_3x_4+x_5x_6\) over the
integers. Add to \(P\)
\[
                 2^{s-2}(r-1)\prod_{i=7}^{s+2}(1-x_i).            \tag{3}
\]
This is an integral character combination since its degree is
at most \(s-2\). It leaves \(f\bmod2\) unchanged. On \(U\)
it changes exactly one next bit, where all three pairs are one
and the other coordinates vanish. Indeed the only possible
values of \(r\) on this slice in \(U\) are one and three.
This supplies the last independent bit. The same change works
in a larger ambient space by ignoring the extra coordinates.

**Restoring the lost parity.** Take \(\mu=3\) and work inside
the span. Write \(x\) for the six active coordinates and \(t\)
for the remaining \(s-4\). The slice in (3) can be replaced
by *any* graph \(t=Lx+c\), using affine binary coordinates.
Every such slice must meet the additional set. The constant
graphs require at least \(2^{s-4}\) vertices. At equality the
map \((x,t)\mapsto t+Lx\) must be bijective on these vertices
for every \(L\). Two distinct \(x\)'s would allow a collision.
This proves necessity of a whole fibre.

The six-variable quadratic can equally be written
\(1+\binom{j}{2}\bmod2\), \(j\) the Hamming weight of \(x\).
Indeed the latter has nonsingular polar matrix with off-diagonal
ones and weight 28. In a symplectic basis a translation removes
the linear terms, and the weight fixes the constant. Take the
extra fibre over the all-ones vector. Any outside point can be
taken to this point preserving the quadratic \(Q\). For two
points of equal value with difference \(v\), the affine involution
\(x\mapsto x+(1+Q(x+v)+Q(x))v\) interchanges them.

Use the weights
\[
                        w(x,t)=(j-2)(j-3)/2 .
\]
They are odd at weights \(0,1,4,5\), zero at \(2,3\) and six
at the extra fibre. Writing \(w=3-2j+\binom j2\) gives the
six-variable transform divided by 16 equal to \(3,-1,1,0\)
in weights \(0,1,2,\ge3\), respectively. The free variables
multiply this by \(2^{s-4}\) before normalisation and require
trivial frequency there. Hence (1) holds. Only the sum on the
original vertices is read.

**Sharp degrees.** Work in the affine span of dimension \(m\),
projecting the first row to that group algebra. A test on its
coefficients has form \(\lambda(z)=[1](bz)\), where \([1]\)
takes the identity coefficient and \(b\) has coefficients
\(H^\top w/2^s\bmod2\). The radical in (2) is the annihilator
of \(b\). In the variables \(u_i=1+g_i\), the three respective
choices of \(b\) are
\[
   1,\qquad
   u_1\cdots u_\mu+u_{\mu+1}\cdots u_{2\mu},\qquad
   \sum_{1\le i<j\le6}u_i u_j .
\]
For the middle case use coordinate flats, each killing one of
the two disjoint blocks of \(\mu\) coordinates. For the last,
sum the group elements of weight at most two on the six coordinates.
All three are homogeneous of degree \(m-s\).
Multiplication by \(b\) has rank \(|U|\) and is injective on
degree one. For the middle case the two blocks give
\(2^{\mu+1}-2\) independent products before multiplying by the
\(2^{s-\mu}\) common monomials. They consist of the original
sum, each full block times a nonempty proper subset of the
other and the product of both blocks. For the last, take
symplectic coordinates in the exterior algebra, making \(b\)
a sum of three disjoint pair products. Multiplication is the
tensor differential of the three pair complexes, each taking
\(1\) to its pair product and leaving two singletons in homology.
Thus the homology dimension is eight on the six variables
(split each complex into a contractible pair and two singletons).
The rank is \((64-8)/2=28\), multiplied by \(2^{s-4}\).
Each degree-one variable has a surviving product with a different
pair, unique to that variable.

Formula (2) now gives the stated upper bounds. For necessity
restrict to full survival \(E_h\), of positive relative probability.
On \(\mathfrak a^s\) the test reads just the degree \(s\) part,
paired against \(b\) into the top exterior degree. Its contraction
ranks in (T3) are precisely the multiplication ranks by \(b\)
degree by degree, by perfect complementary-degree pairing.
In a larger ambient cube the projection onto the span preserves
these ranks. Thus (T3) gives the same lower bounds and divisibility.
This finishes the proof.

### What the other 36 twists tell us

There is more information at \(s=4\) than merely a change of
prediction probabilities. In the weight coordinates put
\(U=\{x:j(x)\in\{0,1,4,5\}\}\). On \(E_5(U)\) every outside
vertex \(y\) in the six-cube necessarily reaches **height four**.
Its fourth bit and the sum of the 28 fifth bits obey
\[
           B_4(y)+\sum_{x\in U} B_5(x)=\lambda_y(z(m)).
\]
Here \(\lambda_y\) uses the displayed weights after taking \(y\)
to the all-ones vector. Indeed the integral character sum
\(\sum w(x)H_x f\) is divisible by 16, and all terms except
\(6H_y f\) already have this divisibility. Thus \(8\mid H_y f\).
Divide by 16 and reduce modulo two to get the identity.
This costs the same minimum degree as the restored sum, by
restricting to \(E_5\) for necessity.

In particular, given the first row and survival on \(U\), the
36 fourth bits take just two complementary patterns, each of
limiting probability one half in the joint law. Any one earlier
bit outside determines the lost parity with the row known.
For a specified \(y\), conditioning on its survival to height
five picks one pattern. Without field observations the 28 fifth
bits remain uniform under either survival condition since
\(29<32\).

For example, the limiting probability that all 28 twists have
rank zero and exact two-primary group \((\mathbb Z/32)^2\) is
\(2^{-56}2^{-28}=2^{-84}\), by the Smith calculation below and
the plane lifting rule (CU6). Given \(E_5(U)\) the last factor
is unchanged by retaining the first row. If \(y\) too must
survive, this conditional probability given the row becomes zero
on the odd sum and \(2^{-27}\) on the even sum. All these claims
concern the product population, with at least five moving primes.

### Checking the low-weight input through the threshold

Here is a direct proof of the part of the classification needed
for sharpness at \(7D/4\). It also explains why the two shapes
of weight \(7D/4\) have different spans. Work inside the affine
span of a nonempty relation \(U\), keeping the condition of
annihilating degrees below \(s\). The flat case follows from
(T5). Otherwise take a maximal empty flat with direction \(H\)
of codimension \(c\). Then \(c\ge2\) by spanning, and every
other coset meets \(U\). Each such intersection kills degrees
below \(s-c+1\), by restricting to the union of that coset and
the empty flat, of codimension \(c-1\). Its size is at least
\(2^{s-c+1}\) (trivial for nonpositive exponent). Thus
\[
                   |U|\ge (2-2^{1-c})D.
\]
There are no sizes strictly between \(D\) and \(3D/2\), and
only \(c=2,3\) arise here.

For \(c=2\) at least two of the three parts are \((s-1)\)-flats
by this same gap at scale \(D/2\). The third has size \(D/2\)
or \(3D/4\). For any part, its sums on products of \(s-1\)
linear forms on \(H\) define an exterior vector of degree \(s-1\),
since repetitions lower degree. The three vectors sum to zero.
For a flat the vector is the volume of its direction, by
summing monomials in basis coordinates. The sum of two different
such volumes has support their joint span if the directions
meet in codimension at least two in each, and is decomposable
in codimension one. Here support is the smallest space carrying
the exterior vector. To check the first assertion contract
against all but one coordinate of one volume in a common adapted
basis. At least one exclusive coordinate is contracted, killing
the other volume.

If all are flats, their directions therefore span dimension
\(s\) and the original span has dimension \(s+2\), as the
three nonempty cosets are affinely independent. The case \(s=1\)
of three singleton parts is impossible by parity. In dimension
\(s+2\), monomial duality gives a quadratic indicator. Its
polar rank is four by the weight \(3D/2\), so this is the
two-pair shape. Indeed a linear term on the radical would
balance the weights, and for polar rank \(2\mu\) the two
possible proportions otherwise are \((1\pm2^{-\mu})/2\), by
counting independently on the pairs.

If the third part has size \(3D/4\), the preceding equality
case at scale \(D/2\) makes it the symmetric difference of
two \((s-1)\)-flats meeting in codimension two. Its exterior
vector therefore has support of dimension \(s+1\). The first
two directions must span that support and meet in codimension
two. After translating the third part into this support, its
quadratic indicator and the symmetric difference of the two
linear directions have the same quadratic terms, by complementary
monomial summation. Their difference is affine. They have
the same unbalanced weight, so they differ by translation
(remove the linear part on a symplectic complement and use
the weight to fix the constant). The offsets on the three cosets
can be chosen independently. Join each of the first two flats
to its translate in the third coset. This gives two \(s\)-flats
meeting in dimension \(s-3\).

For \(c=3\) equality forces seven \((s-2)\)-flats. Their
direction volumes \(v_y\), indexed by \(0\ne y\in\mathbb F_2^3\)
and extended by zero at zero, depend linearly on \(y\).
Indeed they annihilate the affine functions of \(y\) by the
degree condition. On the full three-cube the affine functions
are their own orthogonal space. The map is injective since
every nonzero index has nonzero volume. Here \(s\ge3\) by
integrality and parity. The directions meet pairwise in
codimension one by decomposability of every sum. Either they
all lie in a space of dimension \(s-1\) or all contain a common
\((s-3)\)-space. To see this take two directions and intersect
a third outside their sum with each. Both intersections must
equal the first two's intersection. Any direction inside the
sum must then contain it as well.

Their joint span \(L_0\subseteq H\) is all of \(H\).
Indeed a linear coordinate killing \(L_0\) gives offset values
\(b_y\) with \(\sum b_y v_y=0\) by the moment condition of
degree \(s-1\). These satisfy \(\sum b_y y=0\), so are affine
on the seven indices by dimension. Spanning excludes any nonzero
such coordinate on \(H\). Thus in the first case the original
span has dimension at most \(s+2\), giving the quadratic shape
of polar rank six by the weight \(7D/4\). In the common-space
case quotient by that space. The seven parts now have form
\(\{b_y,b_y+y\}\) in three further coordinates, by linearity
and injectivity of the volumes. Their degree-two moments vanish
(multiply by a top monomial in the common variables). Thus
\(\sum b_y\wedge y=0\), since \(\sum y_i y_j=0\) for distinct
indices. Modulo the seven lines \(\langle y\rangle\) these
are three independent conditions on fourteen bits. Affine maps
\(y\mapsto b_y\) give eleven dimensions of solutions, since
only scalar linear maps are pointwise in the lines. Indeed
comparing \(y,z,y+z\) puts the constant in every two-plane,
hence makes it zero. Subtract this affine map. The two graphs
of zero and identity, with their intersection removed, give the
other shape of weight \(7D/4\).

### A check at heights five and six

The following Python 3 computation works directly on the signed
character rows. It pivots on the least valuation modulo \(2^{s+1}\)
and counts valuations \(0,\ldots,s,\ge s+1\). The first 28-point
set requires 56 zero digits after accounting for the augmentation.
Adding any one of the other 36 vertices costs just one more bit.
The other 28-point shape in dimension seven already has the
readable parity. At height six all 1,296 choices of one additional
vertex in each of two parallel slices are checked. Exactly 36
restore the parity. This tests the finite linear algebra, without
sampling twists or checking the arithmetic distribution theorem.

~~~python
def smith(U, d, s):
    mod = 2 ** (s+1)
    A = [[(-1)**((x & v).bit_count()) % mod for v in range(1<<d)]
         for x in U]
    D = [0] * (s+2)
    while A:
        t, i, j = min(((a & -a, i, j) for i, row in enumerate(A)
                        for j, a in enumerate(row) if a), default=(0, 0, 0))
        if not t:
            D[-1] += len(A)
            break
        r = A.pop(i)
        inv = pow(r[j]//t, -1, mod)
        A = [[(u - (row[j]//t)*inv*v) % mod for u,v in zip(row,r)]
             if row[j] else row for row in A]
        D[t.bit_length()-1] += 1
    return D

U = {x for x in range(64) if x.bit_count() in (0,1,4,5)}
Y = set(range(64)) - U
V = {x for x in range(128) if (x < 16) != (x & 14 == 0)}
assert smith(V,7,4) == [1,7,12,7,1,0]
assert smith(U,6,4) == [1,6,14,7,0,0]
assert all(smith(U|{y},6,4) == [1,6,15,6,1,0] for y in Y)
for g in range(64):
    value = sum((-1)**((x & g).bit_count()) * (x.bit_count()-2)
                * (x.bit_count()-3)//2 for x in range(64))
    assert value == 16*{0:3, 1:-1, 2:1}.get(g.bit_count(),0)

W = U | {x+64 for x in U}
for y in Y:
    for z in Y:
        D = smith(W|{y,z+64},7,5)
        assert D[5:] == [int(y==z),0]
~~~

## Finite control on one plane

Here is a separate group calculation for \(m=2,t=1,S=F\), after
discarding the old extra quadratic labels. In GAP 4.15.1 run the
following block with `gap -q -b -T`. It represents the two-step group
by left translations on itself and adds the residual action and
one shear. For each of its 35 normal subgroups, test conjugacy in
the quotient of the four normalised representatives at each old
bit. In order they have new bits \(0,0,1,1\) and shear bits
\(0,1,0,1\). This checks the fibres directly, without using the
radical formula. For **both** old bits 32 quotients are balanced,
two separate the bit at degree 6144 and one at degree 12288.
The two degree-6144 fields differ by whether one keeps the new
bit or adds the prescribed old one. Their intersection forgets
both. This internal check illustrates the proof and does not
compute arithmetic Frobenius elements.

```gap
# Enumerate normal quotients for one plane and one difference, no auxiliary H.
V:=GF(2)^2;; n:=AsList(V);;
SpaceP:=Cartesian(n,n,n,n,[0,1],[0,1]);;
sp:=function(x,y) return Int(x[1]*y[2]+x[2]*y[1]); end;;
prod:=function(w,u)
 local v,j;
 v:=sp(w[1],u[2]);
 j:=v+sp(w[1],u[4])+sp(w[3],u[2]);
 return [w[1]+u[1],w[2]+u[2],w[3]+u[3],w[4]+u[4],(v+w[5]+u[5]) mod 2,(j+w[6]+u[6]) mod 2];
end;;
SpaceP:=Set(SpaceP);;
perm:=f->PermList(List(SpaceP,w->PositionSorted(SpaceP,f(w))));;
RegP:=x->perm(w->prod(x,w));;
T:=List(Filtered(SpaceP,w->Sum(w{[5,6]})+Sum(w{[1..4]},x->Number(x,IsOne))=1),RegP);;
Z0:=RegP([Zero(V),Zero(V),Zero(V),Zero(V),1,0]);;
Z1:=RegP([Zero(V),Zero(V),Zero(V),Zero(V),0,1]);;
act:=a->perm(x->Concatenation(List(x{[1..4]},u->u*a),x{[5,6]}));;
R:=act([[0,1],[1,1]]*One(GF(2)));;
S:=act([[0,1],[1,0]]*One(GF(2)));;
Shear:=perm(w->[w[1],w[2],w[1]+w[3],w[2]+w[4],w[5],w[6]]);;
G:=Group(Concatenation(T,[R,S,Shear]));;
if List(DerivedSeriesOfGroup(G),Size) <> [12288,3072,1024,4,1] then
  Error("derived series");
fi;
ns:=NormalSubgroups(G);;
if Length(ns)<>35 then Error("normal subgroups"); fi;
verify:=function(bit,U)
  local h,K,z,v,o,samples,part;
  h:=NaturalHomomorphismByNormalSubgroup(G,U);
  K:=Image(h);
  z:=Image(h,R*Z0^bit); v:=Image(h,Z1); o:=Image(h,Shear);
  samples:=[z,z*o,z*v,z*o*v];
  part:=List(samples,t->Filtered([1..4],j->IsConjugate(K,t,samples[j])));
  if ForAll(part,p->Maximum(p)<=2 or Minimum(p)>2) then
    return Index(G,U);
  fi;
  if ForAny(part,p->Number(p,j->j<=2)*2<>Length(p)) then
    Error("a partially biased quotient");
  fi;
  return 0;
end;;
for bit in [0,1] do
  result:=Collected(List(ns,U->verify(bit,U)));
  if result<>[[0,32],[6144,2],[12288,1]] then Error("degree"); fi;
  Print(bit,"  ",result,"\n");
od;
QUIT;
```
