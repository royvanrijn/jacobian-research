# Simultaneous approximation on the nonzero Brauer diagonal

Let \(X=\operatorname{Kum}(E\times A)\) for the curves of conductors
\(431\) and \(228442499\) in the [Brauer calculation](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set).
Write \(X_p^i\) for the locus where the normalized generator has
invariant \(i\), with \(i=0,1/2\). The two places with nonconstant
evaluation are \(p=61,8689\). The Brauer–Manin condition is equality of
the two invariants.

**Theorem (Simultaneous approximation on the nonzero diagonal).**

Every nonempty relatively open subset of
\[
             X_{61}^{1/2}\times X_{8689}^{1/2}\times X(\mathbb R)
                                                               \tag{1}
\]
contains images of rational points on infinitely many distinct common
quadratic twists. Both elliptic curves on each of these twists have
positive rank. In particular there are infinitely many twists of each
sign if only the two finite places are prescribed.

The key is a second way to multiply a point. In addition to multiplying
one elliptic factor, we can multiply along a plane cubic with fixed
ratio of the two ordinates. After rescaling at the two primes this
has the same effect on the first factor modulo \(p\), but changes a
unit in the second coordinate. Combining the operations lets us set
both units independently. Six explicit twists suffice to start the
argument.

This proves a projection of the predicted density. For invariant zero
we give [open subsets with simultaneous approximation](#the-zero-diagonal).
The full zero diagonal and approximation with arbitrary additional
finite places remain open here.

## Two global witnesses

**Proposition (Rational points on the nonzero diagonal).**

Use the chart \(z^2=F(x)H(u)\ne0\), where
\[
 F(x)=x^3-139x-634,\qquad
 H(u)=u^3+\tfrac54u^2-\tfrac{14279023}2u-\tfrac{1122817707359}4,
 \qquad r=-75313433/10144 .
\]
Write \(E^d,A^d\) for \(d y^2=F(x),\,d w^2=H(u)\), so \(z=dyw\).
One point is
\[
 d=-30094,\qquad
 (x,y)=\left(\frac{46931}{3969},\frac{36016}{250047}\right),\qquad
 (u,w)=\left(\frac{57139}{49},\frac{1060058}{343}\right).
\]
Thus \(z=-1148960298439232/85766121\). A second point, used below to
choose coordinates, has \(D=-101\) and
\[
 (x,y)=\left(-\frac{151085}{79524},\frac{43314001}{22425768}\right),
 \quad (u,w)=\left(-\frac{27862041425}{89082},
                        \frac{6576876306257009}{377885844}\right).
\]
Direct substitution verifies both equations. Let \(\alpha_*\) be the
root of \(F\) with residue \(a=51,6492\), respectively. Here are the
residues for the [local test (10)](HECKE_KUMMER_BRAUER_DEPTH.md#the-brauermanin-set).

| \(d\) | \(p\) | \(x\) | \(u\) | \((u+r)/p\) | \(d(x-a)\) |
|---:|---:|---:|---:|---:|---:|
| −30094 | 61 | 36 | 32 | 55 | 10 |
| −30094 | 8689 | 3265 | 3826 | 730 | 5074 |
| −101 | 61 | 36 | 32 | 2 | 51 |
| −101 | 8689 | 5002 | 3826 | 1097 | 2777 |

In every row \(d\) is a unit, the penultimate entry is nonzero and the
last is a nonsquare. Thus both points have invariant \(1/2\) at both
places.

## Coordinates on the whole nonzero locus

Work first on the chart. Fix either prime. Put \(U=(u+r)/p\) and
\(k=-3r+5/4\bmod p\). We have \(v_p(H(-r))=4\),
\(v_p(H'(-r))\ge2\), and \(k\) is a nonsquare. Hence
\[
       p^{-2}H(pU-r)\equiv k U^2\pmod p.                         \tag{2}
\]
In particular \(U\) is a unit throughout the nonzero locus by (10),
and the local twist is necessarily the nonsquare unit class \(D\).
Normalize the lift to \(E^D\times A^D\) by choosing
\(w/(u+r)\equiv\gamma\), where \(\gamma\) is the smaller positive
square root of \(k/D\bmod p\). Hensel's lemma determines \(w\) for
each such \(U\), then \(z\) determines the sign of \(y\).

On \(E^D(\mathbb F_p)\) use the following generators, writing a point
as \(iG+jT\), with \(i\bmod n\) and \(j\bmod2\).

| \(p\) | \(G\) | \(n\) | \(T\) | \((a,0)\) |
|---:|:---|---:|:---|:---|
| 61 | \((36,51)\) | 32 | \((13,0)\) | \(16G\) |
| 8689 | \((5002,3101)\) | \(4304=16\cdot269\) | \((927,0)\) | \(2152G\) |

The two groups are the indicated direct sums. The nonsquare condition
on \(D(x-\alpha_*)\) is exactly **\(i\) odd**. These finite assertions
are checked [below](#finite-certificate). For reduction to the starred
root use the product of the other two entries, with residue \(F'(a)\)
up to a square. At infinity \(D(x-\alpha_*)\) is square by the leading
term and the equation. In particular the nonzero case always has
finite reduction and \(y\) a unit.

Consequently the local chart in question is a disjoint union of full
residue disks in the coordinates
\[
        (P,U),\qquad P=(x,y)\in E^D(\mathbb Q_p),\quad
        \bar P=iG+jT,\quad i\text{ odd},\qquad U\in\mathbb Z_p^\times .
                                                               \tag{3}
\]
All coordinates hereafter with a bar denote reduction. We need to
reach every **pair** of these disks with unrestricted depth.

## The cubic and infinitely many twists

**Lemma (Infinitely many twists near every nonzero rational point).**

Every finite collection of neighborhoods of a rational chart point
with both invariants nonzero contains rational chart points on
infinitely many distinct common twists of positive rank on both sides.
We may shrink at the two exceptional places to preserve (3).

Put \(t=z/F(x)=w/y\). Holding \(t\) fixed gives the projective plane
cubic \(C_t\) with affine equation
\[
                         H(u)=t^2F(x).
\]
Throughout (3) write \(t=ps\), with \(s\) a unit. In coordinates
\((x,U)\) divide by \(p^2\) and homogenize to degree three. By (2) the
special fibre is \(kU^2=s^2F(x)\) in affine coordinates, with the
usual single point at infinity. It is the smooth cubic \(E^D\) via
\[
                         (x,U)\longmapsto (x,\gamma U/\bar s)
\]
on reduction, which takes our point to \(\bar P\). Thus the projective
cubic has good reduction in these coordinates. A line section \(L\)
reduces in divisor class to three times the origin.

For \(R=(x,u)\) on the cubic, let \(B_R=[3R-L]\) in its Jacobian.
For any rational chart point with the nonzero invariants, \(B_R\)
has infinite order. It reduces to \(3\bar P\), of order with two-part
32 at 61 and 16 at 8689. Prime-to-\(p\) torsion injects under good
reduction since the kernel is pro-\(p\). A torsion point could not
have these two different two-parts.

To obtain infinitely many twists, first consider any finite collection
of local neighborhoods of such an \(R\). Infinitely many translates
of the form \(R+mB_R\) return to those
neighborhoods. Indeed the local groups are compact by properness,
and differences of a convergent subsequence of multiples give returns
to the identity with unbounded indices. We use the action of the
Jacobian on the cubic, identifying a point with its degree-one class.
Discard the finitely many points outside the chart.

For a fixed rational squareclass \(d\), these points of \(C_t\) could
come from that twist only if they lift to \(d y^2=F(x)\) over the
cubic. The smooth projective double cover is geometrically integral
of genus seven. Its branch points are the nine simple zeros at pairs
of roots of \(F,H\) and the three poles of order three at infinity.
Indeed the two derivatives are nonzero at each finite pair, and at
infinity the line cuts out three distinct points by \(u^3=t^2x^3\)
in homogeneous coordinates. Thus \(x\) has simple poles there.
Odd valuations give geometric connectedness, and Riemann–Hurwitz
gives \(2g-2=12\). By [Faltings, Satz 7, p. 365](https://math.uchicago.edu/~drinfeld/Deligne%27s_conjecture_Manin_conf/Faltings_argument/Faltings.pdf)
each fixed cover contributes only finitely many rational points.

On any of the resulting twists both factor points have infinite
order. Neither curve has rational two-torsion by irreducibility and
the root matching. A torsion point would have odd order and hence be
a double, making the [cup product (1)](HECKE_KUMMER_BRAUER_DEPTH.md#the-product-and-the-free-quotient)
zero. This also shows that on each such twist the rational points
satisfying the same local opens are Zariski dense in \(X\). Return
multiples on each factor independently give a product of two infinite
sets, dense in the product in the Zariski topology.

## Filling the first disks

Write the two reductions in (3) as
\[
                 (iG+jT,\ hG'+lT')
\]
with primes on the generators at 8689. Initially take \(269\nmid h\).
Use the sixteen labels
\[
                    (j,l,h/i\bmod8),\quad j,l\in\{0,1\},
                   \quad h/i\in\{1,3,5,7\}\bmod8 .              \tag{4}
\]
At this stage we need just one pair of full disks per label, with
any nonzero unit residues \(\bar U\) at the two places.

The [certificate](hecke-slice-profiles/replay/check_kummer_diagonal_431.py)
lists a point \(Q=(u,w)\) on \(A^d\) and one to three points on
\(E^d\) in each row. Transport both ordinates by the same square root
of \(d/D\) at each place, taking its sign to give the prescribed
\(\gamma\) for \(Q\). The labels from the span of the first-factor
points are as follows. A string \(jlm\) denotes \((j,l,m)\).

| \(d\) | labels |
|---:|:---|
| −177661 | 001, 005, 011, 015, 103, 107, 113, 117 |
| −2839 | 101, 115 |
| −1013 | 013, 017 |
| −26986 | 105, 111 |
| −30094 | 007 |
| −894802 | 003 |

The span computation is modulo \((32,2,16,2)\). A coefficient change
by 32 on a point with nontrivial 269-part, checked in every row, lets
us prescribe the 269-part independently.

Here is why the disks are full. On each row let \(P_0\) be the first
listed point of \(E^d\). At each prime the checker finds a multiple of
\(P_0\), with multiplier dividing \(n\), and a multiple of \(4Q\),
with multiplier dividing \(p-1\), in the first formal subgroup but
outside the second. For each factor take the least common multiple of
its two multipliers (including the 4 for \(Q\)). These multipliers
are prime to both 61 and 8689.

An element in the first formal subgroup with parameter of valuation
one generates it topologically. In the integral formal law at infinity
the linear term of multiplication by \(p\) is \(pZ\) and the quadratic
coefficient is divisible by \(p\), by summing the mixed quadratic
coefficient of the law \(\binom p2\) times. Higher terms have valuation
at least \(3v_p(Z)\). Thus each multiplication by \(p\) increases
valuation by exactly one, giving generators of every successive
quotient. Multipliers prime to \(p\) preserve the starting valuation.
The Chinese remainder theorem now gives density in the product of
the two formal subgroups for each factor separately.

For \(P\) the formal coset is its residue disk by good reduction. For
\(Q\), if \(U'\equiv U\bmod p\) with the chosen sign, then
\(v_p(u'-u)\ge2\) and \(v_p(w'+w)=1\). Unless \(Q'=Q\), the slope
for \(Q'-Q\) has negative valuation, so its abscissa has negative
valuation by the addition law. Thus \(Q'-Q\) is in the first formal
subgroup even though the cubic for \(A^d\) has bad reduction. This
proves the required simultaneous density within the starting disks.

## Moving between disks

Consider the closure of rational points in the product at the two
finite places. Each operation below uses **one rational map** at both
places. On the disks where we use it, it takes a full pair of disks
in the closure onto another full pair in the closure.

* \(M_b\) multiplies the first elliptic factor by an odd integer \(b\)
  and fixes the second. It descends through simultaneous negation.
  On residues it gives \((\bar P,\bar U)\mapsto(b\bar P,\bar U)\).
* For \(b\equiv1\bmod3\), \(N_b\) on \(C_t\) sends \(R\) to
  \(R+((b-1)/3)B_R\). On reduction it gives
  \[
               (\bar P,\bar U)\longmapsto
           \left(b\bar P,\bar U\,\frac{y(b\bar P)}{y(\bar P)}\right).
                                                               \tag{5}
  \]
  Indeed \(t\) is fixed and \(y(\bar P)=\gamma\bar U/\bar s\).
* Translate on \(C_t\) by the rational divisor class
  \[
         \left[\sum_{m=1}^3(\alpha_m,\beta_m)-L\right],
         \qquad \beta_m=\frac{634F(c)}{\alpha_m-c}-r,\quad
         c=-19321/2536 ,
  \]
  using the [matched roots (9)](HECKE_KUMMER_BRAUER_DEPTH.md#the-conductors-431-and-228442499).
  The two pairs off the starred root reduce to their two finite
  points of order two, since \(v_p(\beta_m+r)\ge2\). The starred
  pair reduces to infinity since \(\beta_*+r\) is a unit.
  Their sum is \((a,0)\), so this adds \(16G\) and \(2152G'\)
  simultaneously. As in (5), the unit changes by the ratio of
  ordinates.

We take \(b\) odd and prime to both residue characteristics. The first map
then induces a bijection on each disk onto its image disk by the
formal law. For the other maps one may use \((P,s)\) in place of
\((P,U)\). For fixed \(P\), the equation
\(H(pU-r)/p^2=s^2F(x)\) has derivative \(2k\bar U\ne0\) in \(U\)
on reduction, and the prescribed \(\bar s=\gamma\bar U/y(\bar P)\)
lifts uniquely in the other direction as well. For every fixed lift
of \(s\) the smooth projective cubic in the rescaled coordinates has
a local section at a matched pair. Using it as origin identifies the
curve with its Jacobian, and reduction respects the degree-zero
divisor law. In these coordinates the fibre maps are translations
composed with multiplication by \(b\) or by 1. They map full disks
onto full disks by the same formal argument. All resulting first
indices are odd, so the images stay in the chart. The constructions
are algebraic on the smooth family (degree-one classes on a genus-one
curve are represented by unique points), hence continuous on these
opens. Applying them to rational approximants proves the assertion
about the closure.

**First set the two first-factor residues.** For prescribed odd indices
\(i',h'\) with \(269\nmid h'\), choose a starting label (4) with the
desired \(j,l\) and ratio \(h'/i'\bmod8\). The translation adds
16 to \(i\) and 8 to \(h\bmod16\), changing \(h/i\bmod16\) by 8.
It leaves \(h\bmod269\) unchanged. Thus we can arrange equality of
the ratios modulo 16. Now
\[
                 b i=i'\bmod32,\qquad b h=h'\bmod4304
\]
are compatible. Choose \(b\) also prime to both characteristics, and
apply \(M_b\).

**Then set the units.** With these first-factor reductions fixed,
apply \(N_b\) and then \(M_{b'}\), where \(b\) is a unit modulo
\(32\cdot269\), \(b\equiv1\bmod3\), and \(b'b\equiv1\bmod{32\cdot269}\).
All choices can avoid 61 and 8689. This restores the two reductions
and multiplies the two units by the ratios in (5).

1. Take \(b\equiv1\bmod32\) and vary \(b\bmod269\) through all units.
   This fixes the unit at 61. At 8689 the numerator runs over
   \(y(qG'+lT')\) for the 268 indices \(q\equiv h'\bmod16\),
   \(269\nmid q\). Their ratios generate \(\mathbb F_{8689}^\times\)
   for each of the sixteen choices of \(h'\bmod16,l\).
2. Vary \(b\) through all odd residues modulo 32, keeping it 1 modulo
   269. At 61 the ratios from the sixteen ordinates
   \(y(qG+jT)\), \(q\) odd, generate \(\mathbb F_{61}^\times\)
   for either \(j\). Any change at 8689 can be corrected by step 1.

The generation tests are finite and given below. Ratios relative to
any one ordinate generate the same subgroup as all pairwise ratios.
Products of the allowed ratios suffice because the groups are finite.
This sets both units, and the disk argument already covers every
higher digit. Finally, to reach \(269\mid h'\), first choose a
preimage with nonzero 269-part and apply \(M_b\) with
\(b\equiv1\bmod32,\ b\equiv0\bmod269\). This finishes the two-place
proof. The chart is locally dense on the smooth surface and the
evaluation is locally constant, so omitting the boundary has no cost.

## Adding the real place

Start with any rational chart point obtained in the desired two
finite opens. Its two lifts on the common twist are nontorsion.
Each real elliptic curve here is connected since its cubic has one
real root. Thus multiples of either point are dense on its real
circle, even in a fixed arithmetic progression with nonzero step.
By restricting multipliers to \(1\bmod M\) for sufficiently divisible
\(M\) we preserve the two finite opens. Indeed the local elliptic groups
are compact with arbitrarily small open subgroups of finite index.
Independent multiplication therefore gives any real chart target of
the same twist sign.

To change sign, first use this freedom to move close to the two real
roots \(\alpha,\beta\), with \(t=w/y\) close to 1. This is possible
by taking equal small nonzero ordinates on the two twists. For all
\(t\) near 1 the implicit function theorem at \((\alpha,\beta)\)
gives a real arc of \(H(u)=t^2F(x)\) through this pair, parametrized
by \(x\) on a common small interval, since \(H'(\beta)\ne0\).
Choose the rational approximation inside this arc's neighborhood,
so on its own smooth cubic it lies on the arc. On the same real
component there are then chart points of the opposite sign of \(F\).
The class \(B_R\) still has infinite order by the two reductions.
Its sufficiently divisible multiples return within the required
finite opens and are dense in the real identity component of the
Jacobian, a circle. Translation moves the rational point across the
root to the other sign. Independent multiplication on that twist
finishes real approximation. Applying the genus-seven argument inside
the resulting three opens proves (1), including infinitude.

## The zero diagonal

**Corollary (Images on the zero diagonal).**

In the local lifts (3) let \(([b],[e])\) multiply the two factors by
fixed nonzero integers with \(be\) even. At **both** primes use the
same \(b,e\). Take the image of the nonzero locus in the chart,
omitting images off the chart. Rational points on infinitely many
distinct twists approximate every target in the product of these
two images and \(X(\mathbb R)\).

Indeed the maps descend, are open on these charts by étaleness in
characteristic zero, and kill the invariant by bilinearity. They
preserve the twist there. At infinity every chart point has a chart
preimage by connectedness and surjectivity of multiplication on the
two real circles. The assertion follows by taking preimages in (1).

For example \((b,e)=(2,1)\) gives the full disks with \(U\) any unit,
\(j=0\) and \(i\equiv2\bmod4\) in the respective local coordinates.
The doubling map sends odd indices onto exactly those indices, and
is invertible on the formal subgroup. These results miss at least
the other local squareclasses. The zero locus includes, for instance,
points lifting to the untwisted product near the two origins.

## Finite certificate

Run from the repository root with Python 3.12.3, standard library only.

    python3 research/arithmetic/hecke-slice-profiles/replay/check_kummer_diagonal_431.py

The checker uses exact rational coordinates as inputs. It does not
rely on a rank computation, a complete point search or a Selmer
converse. It verifies both witnesses, (2), the group tables by repeated
addition and full point counts, and the nonsquare tests. For example
at 61 the first ordinate in the \(j=0\) list is 51 and the next is
60. Their ratio already has order 60. In general the code tests for
each prime divisor of \(p-1\) that some ratio has nontrivial
\((p-1)/\ell\)-th power. The factorizations are \(60=2^2\cdot3\cdot5\)
and \(8688=2^4\cdot3\cdot181\).

For the formal tests on \(V=P_0,4Q\), it calculates \((m-1)V\) modulo
\(p^2\) by the chord law with unit denominators, requiring reduction
to \(-V\) and a different abscissa modulo \(p^2\). Since the ordinate
of \(V\) is a unit, the final addition has slope of valuation \(-1\)
and result with abscissa of valuation \(-2\). Equivalently its
parameter at infinity has valuation one. The calculations with \(4Q\)
start after two exact rational doublings. Finally it enumerates each
span for (4) by coefficients modulo 32, the exponent of the finite
two-group. The internal run covered all sixteen labels and passed all
eighteen ratio tests. Changing a witness, a starting point or a group
generator, and dropping the last twist, each caused rejection. Independent replay, specialist review and formal
verification remain outstanding.

## Comparison and remaining question

[Konstantinou, Navone and Spencer, v2, Theorems 1.1–1.3 and Proposition 2.1](https://arxiv.org/pdf/2612.02165)
give self-product results and a sufficient criterion in which the
twist may depend on the target pair. Here a single twist cannot approximate arbitrary pairs of
local twist classes. Even on (3) the common powers at the two primes
must be coordinated. [Goel, v2, main theorem and §1](https://hexagonmath.org/pdf/2612.04117v2)
uses automorphisms of the self-product for \(y^2=x^3-x\) at a
density-one set of primes. Neither result gives the two-place
statement here. The ratio-of-ordinates pencil itself is classical,
see [Kumar and Kuwata, §2, equation (2.2)](https://arxiv.org/pdf/1409.2931).
We use its good reduction after rescaling, with rational divisor
classes in place of a global choice of origin. No priority claim is
made.

The remaining density question is whether every finite product of
local opens meeting the Brauer–Manin set contains a rational point.
Already at the exceptional pair we need to cover the rest of the
zero diagonal. For additional finite places one must also realize
their twist classes and approximation conditions while preserving the
two required invariants. The argument for (1) imposes no such control.

The [extension at 19](HECKE_KUMMER_19.md) adds the full 19-adic
surface to (1). It uses the two tangent constructions at infinity
and returns to the exceptional disk to reach both ramified classes.
It also adds 19 to the zero-diagonal images for doubling either factor.
