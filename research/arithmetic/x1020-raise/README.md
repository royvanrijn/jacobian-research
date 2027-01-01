# Rank-raising base changes of X1020

The compact [rank-17 pencil](../x1020/README.md) admits **at least
40,076 distinct quadratic covers of the parameter line** over $\mathbb Q$,
each rational and each giving generic Mordell–Weil rank at least 18.
Of these, 52 split over $r=2$. Every one of their 1,326 unordered pairs
gives a degree-four cover of genus one with infinitely many rational
points and generic rank at least 19 on the pulled-back surface.

Distinctness here is over the fixed $r$-line. We do not count isomorphism
classes of elliptic surfaces or of abstract genus-one curves. The rank-19
construction uses the function field of a genus-one curve. Rank 19 over
a rational function field remains open for this approach.

## Small examples

For a rational search parameter $u$, put

$$
 r=\frac{-68u^2-91u+75}{-134u^2-325u+165},\qquad
 z=\frac{-9906u^2+2340u-9360}{-134u^2-325u+165}.
$$

Then $z^2=194065r^2-144230r+28681$. Together with the original 17
sections the point below gives rank at least 18 over $\mathbb Q(u)$.
Here $u$ parametrizes this conic, independently of the coordinates
used to construct the original pencil. At $u=-5$ one gets $r=3/4$
and 18 independent rational points. In a bounded test of all finite
rational $u$ of height at most 16, 313 distinct $r$ occurred. The largest
height of $r$ was 79,111. The binary reduction test certified all 18
points at 294 values. The remaining 19 tests were inconclusive.
Height here means the larger absolute entry of a primitive pair.

For rank at least 19 take the smooth projective curve with function field
$\mathbb Q(r)(\sqrt{L},\sqrt{H})$, where

$$
\begin{aligned}
 L &=1735696r^2-83320r-709775,\\
 H &=10678801r^2+19444292r+15458116.
\end{aligned}
$$

The square roots at $r=2$ can be taken as $2463,9852$. This supplies a
point on the base. For a specialization with **19 independent points**
use the positive roots at

$$
 r=-151011911991414373025/137970260341015231181.
$$

One way to find the latter value is to write $t=r-2$ and match the first
three Taylor coefficients of $\sqrt{LH}$ by a quadratic at $t=0$.
Its square minus $LH$ has a triple zero there. The remaining root gives
the displayed $r$, where both factors are squares separately.
The generic proof below does not require independence at every fibre.
Both displayed specializations use the [finite reduction argument](../x1020-search/README.md#certificates)
on the full sets of 18 and 19 points respectively.

## Constructing a section

The strategy comes from [Elkies, §3, Lemma 7 and Proposition 8](https://arxiv.org/pdf/2608.25406).
For his rank-17 K3 with irreducible fibres the trace class modulo twice
the section group controls whether the corresponding divisor splits.
In the height class $2\bmod 4$ a representative of height 6 obstructs
an irreducible quadratic section. This motivates trying short
representatives of height 10. The following calculations work directly
on X1020 and prove the required identities and independence there.

Write $E:y^2=x^3+A(r)x+B(r)$ for the [compact model](../x1020/model.json).
For a trace word $v$ of norm 10 in the recorded Gram matrix, form
$T=\sum v_i P_i=(a/d^2,b/d^3)$ with monic cubic $d$. Take
$k\equiv -b/a\pmod{d^2}$ of degree less than six. The line through
$-T$ of slope $k/d$ leaves a quadratic in $x$ after removing $-T$.
Its discriminant is $d^2 D$, where

$$
 D=\frac{k^4-6ak^2-8bk-3a^2-4Ad^4}{d^6}=s^2 C.
$$

We take $s$ positive rational and $C$ integral with squarefree content.
For each retained word $D$ is a quadratic polynomial. On $z^2=C$ the
point is $(U+Vz,W+Xz)$ with

$$
 U=\frac{k^2-a}{2d^2},\qquad V=\frac{ds}{2},\qquad
 W=\frac{k(k^2-3a)-2b}{2d^3},\qquad X=\frac{ks}{2}.
$$

The [checker](geometry.py) proves the four coefficients polynomial,
compares the constant and radical parts of the curve equation and
checks the slope and the trace. The two conjugate points sum to $T$.

The [enumerator](traces.cpp) suggests a short word per parity class
using a floating-point triangular factorization. We require no
completeness from this step. Exact arithmetic checks the norm, the
section and a rational point on each conic. Each quadratic $C$ has
nonsquare discriminant, is coprime to $4A^3+27B^2$ and has a different
monic normalization. Thus the branch pairs are disjoint, and the conics
are rational by projection from the checked points.

Let $P$ be the new point and $\sigma$ the conjugation. Then
$P-\sigma P$ is nonzero since $V\ne0$. At either branch point it
specializes to the identity on a smooth fibre. In the formal group
there, multiplication by a positive integer $n$ has leading term $nZ$.
The residue characteristic is zero, so a nonzero parameter of positive
valuation cannot be killed by $n$. Thus $P-\sigma P$ has infinite
order. Applying $1-\sigma$ to a relation shows that $P$ is independent
of the pulled-back 17 sections.

## Combining two covers

For distinct $L,H$ in the catalogue each of the four branch points has
two points of ramification index two above it in the degree-four
compositum. Riemann–Hurwitz gives $2g-2=-8+8=0$. Each of the two
sign changes fixes the other new section and the original 17. Applying
the two differences separately proves independence of all 19.

For each pair split at 2, choose the point over 2 with both square roots
positive as origin. To prove positive rank of this base, map it to
$w^2=L H$ by multiplying the two roots. In the coordinate $t=r-2$ write

$$
 w^2=q^2+dt+ct^2+bt^3+at^4,\qquad q>0.
$$

Put
$$
 x=\frac{2q(w+q)+dt}{t^2},\qquad
 y=\frac{(x^2-4aq^2)t-dx-2q^2b}{2q}.
$$
Substitution gives the cubic
$$
 y^2=x^3+cx^2+(bd-4aq^2)x+ad^2+q^2b^2-4acq^2.
$$
The origin maps to infinity. Changing one sign over 2 gives $w=-q$,
hence by expansion $x=d^2/(4q^2)-c$ and $y=-(dx+2q^2b)/(2q)$.
The map extends over the smooth projective curves. Pushing forward
the difference of the two points in the degree-zero divisor class
group shows that infinite order on the cubic suffices.

At two odd primes $p,\ell$ of good reduction the checker finds orders
$h,k$ of this point with $h\ne k$, $\ell\nmid h$ and $p\nmid k$.
For rational torsion of order $N$, injectivity on prime-to-residue-characteristic
torsion would make $N/h$ a power of $p$ and $N/k$ a power of $\ell$.
The two nondivisibilities force $N=h=k$, a contradiction. For the
displayed pair the orders are 7 at 19 and 6 at 29. This gives
infinitely many rational points on the base, hence infinitely many
$r$ since the cover is finite.

## Replay and use

Run in this directory with SageMath 10.9. The full catalogue uses
a C++17 compiler. The default checks both examples. The second command
also checks the catalogue, all 1,326 pairs and the bounded sample.

```sh
sage -python geometry.py
sage -python geometry.py --all --sample
```

To use the small cover from Sage Python, take its coordinates on the
original compact equation before clearing denominators.

```python
from geometry import SHORT, cover, parameter, point, load_surface

t, z = parameter(-5)
E, P = load_surface(t)
P.append(E(*point(cover(SHORT), t, z)))
```

Use `--export /path/to/new.jsonl` to emit the catalogue. Each row gives
the trace word in the original basis, the coefficients of $C$ in
ascending order and a projective point $[n,d,z]$ with $r=n/d$ and
square root $z/d$. Call `cover(word)` to recover the five polynomials.
The examples use the words `SHORT`, `FIRST` and `SECOND`.
These are internal exact checks. The [bounded point search](../x1020-search/README.md#score-selected-follow-up)
is separate from the generic proof.
