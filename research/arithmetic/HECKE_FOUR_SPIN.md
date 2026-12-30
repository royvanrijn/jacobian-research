# The individual second pairing on the four-prime row

Fix $a=13,b=137,p=181$. Let $q$ run over the primes $3\bmod4$
nonsquare modulo $431$ that miss $a,b$ and meet $p$ in the
[prime graph](HECKE_RADO_VALUES.md). Write $A_q=E_{-abpq}$ for the
twist of $[1,-1,1,-9,-8]$, and $r_p(q)=v_2(c(abpq))-2$,
allowing infinity. On the half of this row with $r_p(q)>1$, we give
an exact residue formula for
\[
 b(q)=\mathbf1_{\{r_p(q)=2\}}.
\]
It works with $p$ fixed, including for a possible exception in
[the comparison between third primes](HECKE_FIXED_FOUR.md).
The calculation below applies unchanged to any independent
triple of distinct vertices in $\mathcal P_1$.

The old proof compares $p$ with a second choice $t$ at the same $q$.
It leaves one arbitrary sign on each component of the comparison graph.
Instead keep $p$ and compare $q$ with a **fixed** $w$ in a ray class.
The class at $p$ repairs a local four-Selmer lift at $q$. Its two
contributions to the pairing cancel by reciprocity. The remaining
sign is a product of quadratic residue symbols of a generator at
other primes over the same rational prime. We call such a product a spin.

**Theorem 1 (the individual sign).**
There are at most two fields $J$ of degree 96 in the construction
below. In them a finite union of narrow ray classes of degree-one
primes counts each $q$ with $r_p(q)>1$ exactly twice, and no other
rational primes, away from the fixed bad places. Take two primes
$\mathfrak q,\mathfrak w$ in the same one of these classes, over
distinct $q,w$. Write $(z)=\mathfrak q/\mathfrak w$ with $z$ positive
at every real place and congruent to one at the finite modulus.
Then
\[
 (-1)^{b(q)+b(w)}
     =\left(\frac{P(z)}{\mathfrak q}\right)_J
      \left(\frac{P^t(z)}{\mathfrak w}\right)_J.                    \tag{1}
\]
Here $P$ multiplies 48 specified conjugates and $P^t$ uses the
reverse relation. Neither product includes the identity embedding.
The first symbol reduces to three symbols in a degree-eight field,
at two linear primes and one quadratic prime above $q$. The second
symbol has fixed denominator once $w$ is chosen. Formula (1) is
unconditional. It needs one initial bit per class. For example
$w=487$ gives $c(13\cdot137\cdot181\cdot487)=-208$, hence $b(w)=1$.

**Theorem 2 (conditional distribution).**
Under the [short real character sum conjecture](https://arxiv.org/pdf/1809.09597#page=7)
of Koymans and Milovic, §2.5, the relative natural densities on
the specified row are
\[
 \Pr(r_p=1)=\tfrac12,\qquad
 \Pr(r_p=2)=\tfrac14,\qquad
 \Pr(r_p>2)=\tfrac14.                                              \tag{2}
\]
The first is unconditional. The instance $C_{1728}$ suffices
for this row. Under the conjecture for all fixed exponents the
second bit is fair on the survivors even after any fixed
positive-density Frobenius refinement of that set. Thus under
that assumption no fixed Galois extension determines this bit
even up to a set of density zero among the survivors.

By the [lifting and coefficient rules](HECKE_SHA_PROGRAMMING.md#1-from-a-graph-kernel-to-an-exact-group),
the middle event gives rank zero and $\operatorname{Sha}[2^\infty]
\simeq(\mathbb Z/4)^2$. Equivalently $c(abpq)\equiv16\bmod32$.
The unresolved issue for unconditional infinitude at $181$ is
oscillation of an individual spin on primes. The last event of
(2) includes zero coefficients.

## 1. Fields and markings

Write $V=E_1[2]$ and $e$ for the additive Weil pairing. Use
inhomogeneous cochains. Products of vector cochains include the
Weil pairing in the indicated order. Fix cocycles $x=a_a,y=a_b$
and $u=a_p$ for the singleton classes. The Selmer plane of $A_q$
is $\langle x,y\rangle$, and on the survivors the two classes
lift to four-Selmer. The value of the second Cassels–Tate form
on $x,y$ is $b(q)$ by [the four-factor criterion](HECKE_FIXED_FOUR.md#1-the-question-and-the-result).
Set $\Sigma=\{2,431,a,b,p,\infty\}$.

Choose a primitive $d\gamma=y\smile x$ in $\mathbb F_2$ unramified
outside $\Sigma$. This is possible by Kummer isotropy on $E_{abp}$,
Brauer injectivity and subtraction of quadratic characters to kill
extra odd inertia. At a marked place over a prime of our row we may
take Frobenius to act by a fixed transposition $\sigma$ on $V$ and
to have $x=y=0$ on it. Indeed the two local classes vanish, and
conjugation can simultaneously change their two coboundary vectors
arbitrarily by [joint evaluation](HECKE_RADO_VALUES.md#why-half-of-all-primes-work).
The value of $\gamma$ there is independent of such a marking by
the [local comparison, (5)–(6)](HECKE_SHA_PROGRAMMING.md#the-local-comparison).
Use two disjoint parts according to that value. On the part of
value one add the quadratic character of $-1$ to $\gamma$, as
$q\equiv3\bmod4$. Thus in each part the chosen primitive has value
zero. We use its own field for each part.

The following action on $\mathbb F_2\oplus V\oplus\mathbb F_2$
has image $G$ of order $6\cdot4^2\cdot2=192$,
\[
 g(d,v,c)=(d,g v+d x(g),c+e(y(g),g v)+d\gamma(g)).                \tag{3}
\]
The primitive equation gives the action. All pairs of translations
occur over the residual field, and their commutators give the
independent central flip, proving the order. Let $N$ be its field.
Use $s=(\sigma,0,0,0)$ in the coordinates
$(g|_V,x(g),y(g),\gamma(g))$, $H=\langle s\rangle$, $J=N^H$.
On $G/H$ take the invariant relation with row at $H$ given by
$\gamma(h)=1$ on $hH$. This is well defined since multiplication
on either side by $s$ preserves $\gamma$. Define
\[
 P(z)=\prod_{\gamma(h)=1}h(z),\qquad
 P^t(z)=\prod_{\gamma(h^{-1})=1}h(z)                              \tag{4}
\]
with each product over cosets $hH$. The results belong to $J$.

For a prime in this part the degree-one primes of $J$ correspond
to markings with Frobenius $s$, modulo $H$. There are eight.
Indeed $C_G(s)$ has residual action in $\langle\sigma\rangle$,
translations in the two fixed lines and arbitrary central bit.
Divide its order 16 by two. Equivalently fix one marked place of
$N$ and use the cosets fixed by $s$.

For each survivor $w$, choose four-Selmer cocycles $x_4,y_4$ of
$A_w$ with doubles the **given** cocycles $x,y$. Call a marking
normalized if both lifts vanish on its inertia. This condition
depends only on the marked degree-one prime in $J$.
Here are the details.

* Both lifts are local coboundaries at $w$. A Kummer point reducing
  to zero modulo two is twice a local point. The group of local
  points modulo two is generated by the nonzero rational two-torsion
  point. Indeed its size is two by the odd residue characteristic
  and the transposition, and that point has no rational half since
  inertia acts by $-1$ on four-torsion. Doubling a local point
  therefore gives zero modulo four.
* For a local coboundary $dD$ of the lift, $2D\in V^\sigma$,
  since the prescribed residual cocycle vanishes locally. The lift
  vanishes on inertia exactly when $2D=0$. Then subtracting a
  coboundary of an element of $V$ makes it identically zero locally.
  Choices of global lifts differ by a $V$-cocycle in the Selmer
  plane, by Kummer compatibility with inclusion. These differences
  are unramified at $w$.
* Under conjugation by $h$, the vector $2D$ goes to
  $h(2D)+x(h)$ for the first lift, and likewise with $y$ for
  the second. This follows by conjugating the coboundary. Elements
  above $H$ preserve the zero test, and the centralizer supplies
  all four pairs of fixed-line translations with equal multiplicity.
  Thus precisely two of the eight markings are normalized.

## 2. Transporting the lifts within a ray class

In $J$ take the modulus consisting of all real places, $8$ at
the dyadic places and exponent one above the odd primes of $\Sigma$.
Keep exactly the ray classes containing a normalized degree-one
prime $\mathfrak w$ of a survivor in this part. We show that
**every** degree-one prime $\mathfrak q$ in any kept class is
likewise normalized and lies over a survivor in the same part.

On $G_J$ the following functions are quadratic characters.

* The action on $N/J$ is a character. For the unique nonzero
  functional $\lambda$ on $V/(\sigma-1)V$, so is $\lambda u$,
  since the action preserves $\lambda$.
* Choose $\eta$ with $d\eta=y\smile u$ unramified outside $\Sigma$
  as for $\gamma$, using the common Selmer group on $E_{abp}$.
  Then $\eta|_{G_J}$ is a character since $y|_{G_J}=0$.

All are unramified outside $\Sigma$ and trivial on the local ray
units, which are squares there. By [ray reciprocity, Milne V.3.5](sources/milne-cft403.pdf#page=167)
their values agree at $\mathfrak q,\mathfrak w$. In particular
Frobenius is $s$, and $\lambda u=1$. The norm of the generator $z$
in Theorem 1 is $q/w$, positive and locally square on $\Sigma$.
This also fixes $q\bmod 8$ and $(q/431)$. The local comparison
(5)–(6) applied to $y,x$ gives equality of the two first pairings,
since $x=y=\gamma=0$ on both marked local groups. Thus $q$ survives.
For two distinct primes in the class over the same rational prime,
one may first use a third prime over another rational prime.
Such primes exist by the ray class field and Chebotarev over $J$,
since the prime ideals of residue degree greater than one have
density zero. Below assume $q\ne w$.

Normalize $x_4,y_4$ to be zero locally at the marked $w$.
Let $\chi$ be the binary character of $q/w$. Take the Kummer
cocycle of $z$ in the permutation module of its 96 embeddings
(one square root per embedding). Send a basis vector at $hH$ to
$h(1,0,0)$ in (3). The map is equivariant, and the image is
a cocycle $(\chi,U,S)$ by the norm identity, so
\[
 dU=x\smile\chi,\qquad dS=y\smile U+\gamma\smile\chi.              \tag{5}
\]
On $\Sigma$ the permutation cocycle is a coboundary. In particular
$U$ is locally Kummer there, being a coboundary plus a multiple
of $x$. At the marked $q,w$ the only odd valuation is at $H$,
so the tame inertia value is $(1,0,0)$. Here $U,S$ are unramified
cocycles by the local vanishing of $x,y,\gamma$. Elsewhere outside
$\Sigma$ everything is unramified.

At $q$, $x_4$ is unramified with values in $V$ because $x=0$
there. Choose $\delta\in\mathbb F_2$ so that
\[
 \lambda\big((x_4+U)(\operatorname{Fr}_q)\big)+\delta=0 .
\]
Replace $(U,S)$ by $(U',S')=(U+\delta u,S+\delta\eta)$.
This preserves (5), and
\[
              x_{4,q}=x_4+U'+\chi x                               \tag{6}
\]
is a four-Selmer lift on $A_q$, where $\chi x$ denotes a
pointwise product. Indeed the action on four-torsion changes
by $(-1)^\chi$. The resulting differential of $x_4$ is
$\chi\smile x$, canceled by the correction in (6). At $q$ the
unramified $V$-cocycle in (6) is now a coboundary since
$\lambda u(\operatorname{Fr}_q)=1$. At $w$ it is unramified
on a good curve, and on $\Sigma$ the character splits and
$u$ is locally Kummer for $A_w$ there. This last assertion uses
the nonedges from $p$ to $a,b$ and the ramified line at $p$.
At all other places use good unramified conditions.

The same transport works for $y$, sending the basis at $hH$
to $(1,y(h))$ with the affine action on these points. Only the
first two coordinates of the construction are needed. Both
lifts have zero inertia at $q$, proving the ray class assertion.
The correction by $u$ could not simply be omitted. An arbitrary
unramified class on $V$ at $q$ need not lie on the ramified twist
line.

## 3. Evaluating the pairing

Write $C=A_w$ and let $R$ be its restriction of scalars back
to $\mathbb Q$ after base change to $\mathbb Q(\sqrt{q/w})$.
Use the sum and second coordinate on its torsion after splitting.
The sum-and-difference isogeny from $A_w\times A_q$ sends
$(x_4,x_{4,q})$ to the two-Selmer cocycle $X=(x,U'+\chi x)$.
Likewise obtain $Y$ with sum $y$. For the first pairing on $R$,
\[
                 B^R_1(X,Y)=b(w)+b(q).
\]
This is [the isogeny identity (9)](HECKE_SHA_PROGRAMMING.md#5-lowering-the-pairing-index)
at step two. It is important here that we used the actual images
of four-Selmer lifts. We did not assume that arbitrary lifts
through the sum give the same answer.

Choose $d\Gamma=y_4\smile x_4$ with values in $\mu_4$ written
additively, reducing to $\gamma$. As in
[the four-coordinate calculation](HECKE_PRIME_SPIN.md#a-four-coordinate-lift)
use local Kummer isotropy, Brauer injectivity and subtraction of
fourth-root Kummer cocycles to kill inertia away from $\Sigma,w$.
At the marked $w$ too the restriction of the primitive is a
cocycle since the two inputs vanish there. Kill its inertia
by the Kummer cocycle of $w$. The discrepancy of the reduction
from $\gamma$ is a quadratic character unramified outside $\Sigma$,
so correct it by the fourth-root Kummer cocycle of a rational
representative supported there. This keeps the marked inertia zero.
The primitive need not vanish on **conjugate** inertia groups at $w$.

The local formula we need is
\[
 b(q)+b(w)=\sum_{v=q,w}
       \big(\Gamma(\operatorname{Fr}_v)/2+S'(\operatorname{Fr}_v)\big).
                                                                    \tag{7}
\]
Here the restriction of $\Gamma$ is even at both marked places.
We check the differences from the calculation for three-cycles.
Use [Morgan–Smith, Definition 3.2](https://arxiv.org/pdf/2103.08530v3#page=11)
with the cup order interchanged as in the
[proof of (3)–(4)](HECKE_PRIME_SPIN.md#a-four-coordinate-lift).
In sum and second coordinates take the cochain lift
$f=(x_4,\widetilde U'+\chi x_4)$ of $X$ on $R[4]$, with tildes
denoting arbitrary lifts and $\chi$ lifted to zero or one.
Its differential is diagonal, say $(0,2d_0)$. A primitive of
$y\smile d_0$ is
\[
 \epsilon=
 \frac{-y_4\smile\widetilde U'-\Gamma\smile\chi+d\widetilde S'}{2}
       +S'\smile\chi+y\smile(\chi U'+U').
\]
The cochain computation of (4) there uses only (5) and the
sum-coordinate action, so applies before imposing any local
conditions. The pairing with a diagonal discrepancy uses just $y$.

At places in $\Sigma$ use split local four-Kummer lifts of $X$
with sum $x_4$. In the local invariant the second coordinate
of that lift replaces $\widetilde U'$. Kummer isotropy kills
the numerator after this replacement and hence its half by
$H^2(\mu_2)\hookrightarrow H^2(\mu_4)$. It also kills
$y\smile U'$. At good unramified places away from $q,w$ use
unramified lifts with prescribed sum, obtained by lifting the
Frobenius value. There the entire invariant is unramified.

At **both** marked places we need a local four-Kummer lift
with sum exactly $x_4$ so the discrepancy pairs via $y=0$.

* At $w$ we have $x_4=0$. The unramified $U'$ lifts to a
  four-Kummer cocycle on the good curve $A_q$. Use the
  anti-diagonal inclusion of $A_q$ into $R$.
* At $q$ the $V$-valued $x_4$ lifts through doubling to a
  four-Kummer cocycle on the good curve $C$. Its diagonal
  inclusion has sum $x_4$ and reduction with second coordinate
  $x_4$. The latter differs from $U'$ by a $V$-coboundary by
  (6). Adjust by a coboundary in the anti-diagonal, lifting
  its degree-zero vector to four-torsion. This preserves the sum.

Thus only $\epsilon$ contributes at these two places. At $w$
we have $y_4=0$. At $q$ the term with $y_4$ is unramified,
using an unramified cochain lift of $U'$ on $C$. In both cases
take $\widetilde S'$ unramified. Apart from unramified terms
this leaves $(\Gamma/2+S')\smile\chi$. Pairing an unramified
bit with a ramified quadratic character gives its Frobenius
value, proving (7). No inverse of $\sigma-1$ was used.

Now $\eta(\operatorname{Fr}_q)=\eta(\operatorname{Fr}_w)$ by
the ray condition in Section 2. Hence we can replace $S'$ by
$S$ in the sum in (7). At either marked prime the last coordinate
of (3) is preserved. The Kummer signs over the embeddings with
$\gamma(h)=1$ therefore multiply to the Frobenius sign on a
square root of $P(z)$. This product is a local unit. Thus
\[
             (-1)^{S(\operatorname{Fr}_v)}
                          =(P(z)/\mathfrak v)_J,\qquad v=q,w.     \tag{8}
\]

## 4. Why the relation reverses at the fixed prime

The restriction $\Gamma/2$ to $G_J$ is a quadratic character.
Indeed $\gamma=0$ there and both lifts have values in $V$, on
which the four-Weil pairing is trivial. Evaluate this character
on the principal idèle $z$ by the
[Hilbert product formula, Milne V, Example 5.4](sources/milne-cft403.pdf).
The places over $\Sigma$ contribute trivially by the local square
conditions. Only $\mathfrak q$ and the places over $w$ can
contribute. At $\mathfrak q,\mathfrak w$ the terms are the two
Frobenius values in (7) since the valuations are $1,-1$.

Let $\iota$ be a tame generator at the marked $w$. It acts by
$-1$ on $C[4]$, trivially on $\mu_4$, and
$x_4(\iota)=y_4(\iota)=\Gamma(\iota)=0$. For a place of $J$
over $w$ corresponding to the orbit of $hH$ under $s$,
\[
 \frac{\Gamma(h^{-1}\iota h)}{2}
         =e(y(h),x(h))=\gamma(h)+\gamma(h^{-1}).                 \tag{9}
\]
Use any lift of $h$ to the absolute group. For the first equality
expand $d\Gamma=y_4\smile x_4$ for $k\iota k^{-1}$ and $kk^{-1}$
with $k=h^{-1}$. Inserting $\iota$ negates the transported
$x_4(k^{-1})$ without changing the transported scalar. The difference
is $-2e_4(y_4(k),x_4(k))$, which after halving gives the asserted
bit by invariance of $e$. The second equality is the primitive
equation on $h,h^{-1}$.

At each other place over $w$, $z$ is a unit. Its local factor
is its quadratic residue symbol raised to the bit (9), by
the odd-place Hilbert formula. Multiplying over the orbits
is exactly the symbol of $P(z)P^t(z)$ at $\mathfrak w$, by
taking residue norms to $\mathbb F_w$. Thus the two $\Gamma/2$
terms in (7) together replace the forward symbol at $\mathfrak w$
in (8) by the reverse one. This proves (1).

For the smaller numerator field, let $L$ be the field of
$(1,0,0)$ in (3). Its eight conjugate points are $(1,v,c)$.
Since $H$ fixes this point, $L\subset J$. Take
$\alpha=N_{J/L}z$. In (4) each fibre over a point with $c=1$
multiplies to the corresponding conjugate of $\alpha$. Frobenius
acts there by $v\mapsto\sigma v$, giving two fixed points
and a two-cycle. Taking residue norms gives the claimed three
symbols of $\alpha$. This finishes the proof of Theorem 1.

## 5. The prime estimate

For the forward relation in (4), a pair is asymmetric exactly
when the last bit of (9) is one. Among elements of $G$ this
has probability $(3/4)(1/2)=3/8$, by independent $x,y$.
It follows that there are precisely
\[
                       96^2(3/8)/2=1728
\]
unordered pairs with just one direction present. There are no loops.

Fix one kept ray class, its $\mathfrak w$, and its initial sign.
Choose an integral inverse ideal representative $\mathfrak c$
prime to the modulus and $w$. Write $(\pi)=\mathfrak c\mathfrak q$
and $(d)=\mathfrak c\mathfrak w$. Then $z=v\pi/d$ with a unit
$v$ taken from a fixed finite list by residue and sign data.
The reverse symbol in (1) is a finite residue test on these
generators since the denominator prime is fixed and its own
embedding is excluded. In the forward symbol $P(v/d)$ gives a
fixed quadratic ray character of $\mathfrak q$ for each choice.
Omit the finitely many primes in the fixed supports. We are left
with precisely the sequences
\[
              \text{finite weight}\ \cdot (P(\pi)/\mathfrak q)_J
\]
in [the directed relation estimate (6)–(8)](HECKE_PRIME_SPIN.md#the-relation-on-embeddings).
Independence of the corrected value from the generator follows
from (1). Neither the nonnormal field nor the reciprocal edges
are covered directly by [Koymans–Milovic, Theorem 1](https://arxiv.org/pdf/1809.09597#page=2).

For clarity, $C_{1728}$ here means that sums of any nonprincipal
real Dirichlet character of modulus at most $B^{1728}$ on any
interval of length at most $B$ are $O(B^{1-\delta})$ for some
fixed $\delta>0$. In the [linear estimate (7)](HECKE_PRIME_SPIN.md#linear-sums),
write $\pi=a_0+\beta$ along a line parallel to 1. After removing
bad primes and even exponents, the squarefree modulus divides
\[
        \prod_{i\to j,\ j\not\to i}(\beta_j-\beta_i)
\]
for the distinct conjugates of $\beta$ on the retained lines.
In fact each remaining prime has just one colliding unordered
pair and odd multiplicity. The displayed product is a nonzero
rational integer by invariance and integrality. Its absolute value
is $O(B^{1728})$ for conjugates $O(B)$. Enlarge $B$ by a fixed
factor. Thus this one instance suffices in (7), with the same
small exceptional ranges and progression decomposition. The
[bilinear estimate (8) and prime isolation](HECKE_PRIME_SPIN.md#bilinear-sums-and-prime-isolation)
are unconditional. This gives mean zero for the sign on each
kept class. Undoing the constant multiplicity two gives (2),
using the [first form law](HECKE_SHA_PROGRAMMING.md#2-a-fixed-row-and-the-next-bit).

For a further fixed Frobenius condition take a common finite
Galois field $M$ containing $N$, the ray class data and the
extra test. On the marked primes of $J$ partition by conjugacy
classes in $\operatorname{Gal}(M/J)$. For a representative $g$
use $J'=M^{\langle g\rangle}$ and count degree-one primes with
Artin symbol $g$ in $M/J'$. Each prime of that class in $J$ has
the same multiplicity $|C_{\operatorname{Gal}(M/J)}(g)|/|\langle
g\rangle|$ by the coset count. Pull the row back along the map
of embeddings to those of $J$ and use the norm to $J$ in the
generator argument, as in [the proof of (6)](HECKE_PRIME_SPIN.md#the-relation-on-embeddings).
The pulled-back relation still has an asymmetric edge and no loop.
The degree can now increase, so use the conjecture for all fixed
exponents. This proves Theorem 2.

## 6. What remains without short character sums

For the named triple one can work just on the ray class marked
by $w=487$. Every degree-one prime in it is over a survivor.
For infinitude it suffices to show that the right side of (1)
is $+1$ infinitely often on this class. Even a limsup of its
prime averages strictly greater than $-1$ would suffice.
The [fixed-divisor estimate (8a)–(8e)](HECKE_PRIME_SPIN.md#a-fixed-divisor-test-for-prime-spins)
gives an alternative sufficient condition. For each of the finite
sequences $s$ just described on that class, including the fixed
weights, improve
\[
  \sup_{R<t\le2R}
   \left|\sum_{\substack{R<N\mathfrak n\le t\\
                          \mathfrak d\mid\mathfrak n}}
                  s(\mathfrak n)\right|=O_{\mathfrak d}(R/\log R)
\]
to little-oh for every fixed squarefree ideal $\mathfrak d$.
This would give balance already on that class. There is no
proof of this improvement here. A bias of the individual prime
sign is compatible with the unconditional bilinear bound alone.

### A test on a sequence of lengths

**Theorem 3 (an unconditional alternative).**
Either there are cutoffs $X\to\infty$ along which the three
empirical proportions in (2) converge to the displayed values,
or the following holds for some $c>0$. For every fixed
$0<\varepsilon<1$ and **every sufficiently large integer** $L$,
at least $L^{96-\varepsilon}$ distinct pairs $(D,t\bmod D)$,
involving at least $L^{48-\varepsilon}$ distinct odd squarefree
moduli, satisfy
\[
 L^{64-\varepsilon}<D\le L^{1729},\qquad
 \left|\sum_{j=1}^L\left(\frac{t+j}{D}\right)\right|
                  >cL/\log L .                                    \tag{10}
\]
In particular to get infinitely many stops at two it would suffice,
for one such $\varepsilon$ and each $c>0$, to fall below **either**
count at arbitrarily large lengths. This allows exceptional moduli
and requires no uniform power saving.

**Proof.**
Assume the first alternative fails. Since the first proportion
converges to $1/2$, the second must stay a fixed distance from
$1/4$ at every sufficiently large cutoff. Consequently the sum of
$(-1)^{b(q)}$ over survivors through $X$ has absolute value
$\gg X/\log X$ by the first form law and the positive row density.
Take $X=(L(\log L)^{22})^{96}$. Discard the interval through
$2^{-j_0}X$ for a sufficiently large fixed $j_0$, using the prime
number theorem. On some dyadic interval $(R,2R]$ left over, one
of the finitely many prime-ideal sequences in Section 5 has a
sum of size $\gg R/\log R$, by the multiplicity two. Prime ideals
of higher residue degree contribute $O(\sqrt R)$. Set $B=R^{1/96}$,
so $B\asymp L(\log L)^{22}$.

Insert the log norm weight, which differs from $\log R$ by
$O(1)$ on the primes in question. In the
[prime isolation formula (8a)](HECKE_PRIME_SPIN.md#a-fixed-divisor-test-for-prime-spins)
take the divisor cutoff a sufficiently large constant. Some
squarefree divisor from this fixed finite list gives an unweighted
sum on its multiples of magnitude $\gg R/\log R$ up to some
endpoint in the block, by partial summation. The sequence, block
and divisor may vary with $L$. All choices affecting the constants
are finite.

Apply [the progression bound (8h)](HECKE_PRIME_SPIN.md#passing-to-progressions-without-losing-a-logarithm)
with truncation $(\log B)^{10}$ and $\Delta=c_1/\log B$ for
sufficiently small fixed $c_1>0$. At least $\gg B^{95}/\log B$
lines have a progression sum exceeding $\Delta B/m$ for a step
$m\ll(\log B)^{20}$ coprime to its odd squarefree conductor $D>1$.
Fix one step and one dyadic conductor range $Q\le D<2Q$ retaining
$B^{95-o(1)}$ lines. We have $D\ll B^{1728}\le L^{1729}$ for
large $L$, with the constant absorbed at the last inequality.
Also $D>B^{1/2}$ by complete periods. Along each such line
translate the progression by $mj$ for $1\le j\le L$ and average.
The endpoint cost is at most $2L=o(\Delta B/m)$. As in
[(8k)](HECKE_PRIME_SPIN.md#repetitions-of-a-shift), with multiplier
one, the triangle inequality gives $\gg\Delta B/m$ starting
points on the line satisfying the sum bound of (10) after
factoring out the character of $m$. In total there are
$B^{96-o(1)}$ occurrences before removing repetitions.

For a fixed conductor and shift the multiplicity is
$B^{o(1)}(1+B^{96}/Q^2)$ by that same packing argument.
Indeed specify the colliding pair over every prime of $D$
in $B^{o(1)}$ ways. For two starting points in the integral
box with those specifications and the same shift, the norm
of the difference is divisible by $D^2$. Both colliding
conjugates agree between the points modulo the chosen prime
in the normal closure. Distinct points are therefore separated
by $\gg Q^{2/96}$ in a box of side $O(B)$.

On the other hand [Hasanalizade, Lin, Luna Martínez, Martin and
Treviño, Theorem 1.3](https://campus.lakeforest.edu/trevino/Explicit_Burgess_for_composite_moduli.pdf#page=3)
bounds the number of distinct pairs in the bin satisfying the
sum bound by $B^{o(1)}Q^{3/2}$. Indeed the Jacobi characters are
primitive of cubefree modulus. Use their complete $2l$-th moment
with $l=900$, so that $L^l\ge\sqrt D$, and absorb fixed powers
of divisor functions and logarithms in $B^{o(1)}$. Combining
the bounds gives
\[
 B^{96-o(1)}\le B^{o(1)}(Q^{3/2}+B^{96}/\sqrt Q).
\]
Since $Q\gg B^{1/2}$ this forces $Q\ge B^{64-o(1)}$.
The shift multiplicity is now $B^{o(1)}$, so there are
$B^{96-o(1)}$ distinct pairs. Finally
[the conductor multiplicity bound (8i)–(8j)](HECKE_PRIME_SPIN.md#repetitions-of-a-conductor)
gives at most $B^{47+o(1)}$ lines for any one $D\ge B^{48}$.
Thus at least $B^{48-o(1)}$ distinct conductors occur. Passing
back to $L$ proves (10). $\square$

The moment bound permits the second alternative at large
conductors. This leaves both unconditional infinitude at $181$
and the full individual distribution open.

### Replay

The [finite group checker](hecke-slice-profiles/replay/check_four_spin.py)
runs from the repository root with Python 3 and assertions enabled.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_four_spin.py

It checks the action on all $192^2$ pairs, the marking count for
each possible pair of local vectors, the forward and reverse
relations on all $96^2$ pairs and the transported scalar in (9)
on 1,024 four-torsion inputs. To check the initial bit as well,
use the SageMath 10.9 Python interpreter with the same dependencies as
[the coding paper](../../unpublished/universal-binary-codes/REPRODUCE.md).

    python3 research/arithmetic/hecke-slice-profiles/replay/check_four_spin.py --anchor

The integer-root count in [verify.py](../../unpublished/universal-binary-codes/verify.py)
gives the old pair coefficients $0,0,4$ in lexicographic order,
then $0,12,-6$ against $487$ and $-208$ at the four-prime index.
The [row replay](hecke-slice-profiles/replay/check_fixed_sha_row.py)
gives the signed coefficient at 487 as part of the full
[coefficient enumeration](HECKE_FIXED_FOUR.md#6-the-triple-13-137-181).
These tests do not construct the fields numerically or replay
the global pairing identity.
